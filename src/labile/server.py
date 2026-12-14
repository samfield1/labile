"""Local web server: `labile serve` opens the editor in a browser.

The browser owns the molecule while editing; the server is stateless except for one orbital
tracking `Session` per client id. Long jobs (clean, Sella, auto-TS, scans, frequencies) run over
a websocket so frames stream back as the optimiser moves.

Local only: binds 127.0.0.1. Nothing is sent anywhere else, which matters for unpublished
structures (see docs/PREP.md, data handling).
"""

from __future__ import annotations

import asyncio
import json
import threading
import time
import traceback
import webbrowser
from pathlib import Path

import numpy as np
from fastapi import FastAPI, HTTPException, WebSocket, WebSocketDisconnect
from fastapi.responses import FileResponse, JSONResponse, PlainTextResponse
from fastapi.staticfiles import StaticFiles

from labile import basis, live, tsclean
from labile import molecule as molmod
from labile.assemble import assemble
from labile.elements import HARTREE_TO_KCAL
from labile.engines import tb
from labile.molecule import Molecule

WEB = Path(__file__).parent / "web"
RUNS = Path.cwd() / "runs"

app = FastAPI(title="labile")
app.mount("/static", StaticFiles(directory=WEB), name="static")


@app.middleware("http")
async def _no_stale_js(request, call_next):
    # ES modules are cached aggressively; after a server update the page would otherwise run old JS.
    resp = await call_next(request)
    if request.url.path.startswith("/static"):
        resp.headers["Cache-Control"] = "no-cache"
    return resp

SESSIONS: dict[str, live.Session] = {}


def _session(cid: str | None) -> live.Session:
    cid = cid or "default"
    if cid not in SESSIONS:
        SESSIONS[cid] = live.Session()
    s = SESSIONS[cid]
    basis.use(s.method)  # orbital endpoints that skip recompute still draw in the session's basis
    return s


def _mol(d: dict) -> Molecule:
    try:
        return Molecule.from_json(d)
    except (KeyError, ValueError) as exc:
        raise HTTPException(400, f"bad molecule: {exc}") from exc


def _restraints(lst) -> list[tsclean.Restraint]:
    return [tsclean.Restraint.from_json(r) for r in (lst or [])]


@app.exception_handler(Exception)
async def _err(_req, exc):  # pragma: no cover - surface errors to the UI
    if isinstance(exc, HTTPException):
        return JSONResponse({"error": exc.detail}, status_code=exc.status_code)
    return JSONResponse({"error": f"{type(exc).__name__}: {exc}",
                         "trace": traceback.format_exc()[-2000:]}, status_code=500)


@app.get("/")
def index():
    return FileResponse(WEB / "index.html", headers={"Cache-Control": "no-store"})


@app.get("/api/health")
def health():
    return {"ok": True, "methods": ["GFN1-xTB", "GFN2-xTB", "IPEA1-xTB"]}


# -- molecule I/O -------------------------------------------------------------------


@app.post("/api/smiles")
def smiles(body: dict):
    m = molmod.from_smiles(body["smiles"])
    if "charge" in body and body["charge"] is not None:
        m.charge = int(body["charge"])
    return m.to_json()


@app.post("/api/load")
def load(body: dict):
    m = molmod.loads(body["text"], body.get("fmt", "xyz"), charge=body.get("charge"),
                     mult=int(body.get("mult", 1)), title=body.get("title", ""))
    return m.to_json()


@app.post("/api/export")
def export(body: dict):
    m = _mol(body["molecule"])
    fmt = body.get("fmt", "xyz")
    if fmt == "xyz":
        return PlainTextResponse(m.to_xyz())
    if fmt in ("mol", "sdf"):
        from rdkit import Chem

        return PlainTextResponse(Chem.MolToMolBlock(m.to_rdkit()))
    if fmt == "xtb":
        rs = _restraints(body.get("restraints")) + tsclean.partial_bond_restraints(m)
        return PlainTextResponse(xtb_input(m, rs))
    if fmt == "molden":
        r = tb.singlepoint(m, body.get("method", "GFN1-xTB"))
        p = RUNS / f"export-{int(time.time() * 1000)}.molden"
        p.parent.mkdir(exist_ok=True)
        basis.write_molden(p, m.numbers, m.coords, r.coefficients, r.orbital_energies,
                           r.occupations, title=f"labile {r.method}")
        return PlainTextResponse(p.read_text())
    if fmt == "orca":
        return PlainTextResponse(orca_input(m, _restraints(body.get("restraints"))))
    if fmt == "gaussian":
        return PlainTextResponse(gaussian_input(m))
    raise HTTPException(400, f"unknown export format {fmt}")


def xtb_input(m: Molecule, rs: list[tsclean.Restraint]) -> str:
    """xtb detailed input ($constrain) for the restraints, for a run outside labile."""
    lines = ["$constrain", "  force constant=0.5"]
    for r in rs:
        a = ",".join(str(i + 1) for i in r.atoms)
        lines.append(f"  {r.kind}: {a}, {r.target:.4f}")
    lines += ["$end", f"$chrg {m.charge}", f"$spin {m.uhf}", "$end"]
    return "\n".join(lines) + "\n"


def orca_input(m: Molecule, rs) -> str:
    out = ["! r2SCAN-3c OptTS Freq", "%geom", "  Calc_Hess true", "end",
           f"* xyz {m.charge} {m.mult}"]
    for s, c in zip(m.symbols, m.coords):
        out.append(f"  {s:<2} {c[0]:12.6f} {c[1]:12.6f} {c[2]:12.6f}")
    out.append("*")
    return "\n".join(out) + "\n"


def gaussian_input(m: Molecule) -> str:
    out = ["%nprocshared=8", "%mem=16GB", "# wb97xd/def2svp opt=(ts,calcfc,noeigentest) freq", "",
           "labile TS guess", "", f"{m.charge} {m.mult}"]
    for s, c in zip(m.symbols, m.coords):
        out.append(f" {s:<2} {c[0]:12.6f} {c[1]:12.6f} {c[2]:12.6f}")
    out.append("")
    return "\n".join(out) + "\n"


@app.post("/api/addh")
def addh(body: dict):
    return _mol(body["molecule"]).add_hydrogens().to_json()


@app.post("/api/perceive")
def perceive(body: dict):
    m = _mol(body["molecule"])
    m.perceive_bonds(orders=body.get("orders", True))
    return m.to_json()


@app.post("/api/fragment")
def fragment(body: dict):
    """3D fragment from SMILES with one attachment point '[*]'. Returns atoms (dummy first)."""
    from rdkit import Chem
    from rdkit.Chem import AllChem

    smi = body["smiles"].strip()
    rd = Chem.MolFromSmiles(smi)
    if rd is None:
        raise HTTPException(400, f"bad SMILES {smi}")
    dummies = [a.GetIdx() for a in rd.GetAtoms() if a.GetAtomicNum() == 0]
    if not dummies:  # no attachment point given: attach through the first atom written
        smi = "[*]" + smi
        rd = Chem.MolFromSmiles(smi)
        if rd is None:
            raise HTTPException(400, f"cannot attach through the first atom of {body['smiles']}; mark the attachment with *")
        dummies = [a.GetIdx() for a in rd.GetAtoms() if a.GetAtomicNum() == 0]
    if len(dummies) != 1:
        raise HTTPException(400, f"{len(dummies)} attachment points (*) in {smi}; use exactly one")
    rdh = Chem.AddHs(rd)
    for a in rdh.GetAtoms():  # embed the dummy as an H stand-in
        if a.GetAtomicNum() == 0:
            a.SetAtomicNum(1)
            a.SetIsotope(2)
    AllChem.EmbedMolecule(rdh, randomSeed=0xC0FFEE)
    try:
        AllChem.MMFFOptimizeMolecule(rdh)
    except Exception:  # noqa: BLE001, S110 - MMFF untyped atoms: keep ETKDG coords
        pass
    d = dummies[0]
    anchor = rdh.GetAtomWithIdx(d).GetNeighbors()[0].GetIdx()
    m = Molecule.from_rdkit(rdh)
    return {"molecule": m.to_json(), "dummy": d, "anchor": anchor}


@app.post("/api/assemble")
def api_assemble(body: dict):
    m = _mol(body["molecule"])
    out, log = assemble(m)
    return {"molecule": out.to_json(), "log": log}


@app.post("/api/pauling")
def pauling(body: dict):
    z1, z2 = int(body["z1"]), int(body["z2"])
    if "order" in body:
        return {"distance": tsclean.pauling_distance(z1, z2, float(body["order"]))}
    return {"order": tsclean.pauling_order(z1, z2, float(body["distance"]))}


REFS = Path(__file__).resolve().parents[2] / "docs" / "refs"
EXAMPLES = Path(__file__).resolve().parents[2] / "examples"


@app.post("/api/examples")
def examples(_body: dict | None = None):
    groups = []
    for root in (EXAMPLES, REFS):
        if not root.exists():
            continue
        for d in sorted({p.parent for p in root.rglob("*.xyz")}):
            items = [{"name": p.stem, "path": str(p.relative_to(root.parent))}
                     for p in sorted(d.glob("*.xyz"), key=lambda q: _natkey(q.stem))]
            groups.append({"group": str(d.relative_to(root.parent)), "items": items})
    return _ts20_groups() + groups


TS20 = Path(__file__).resolve().parents[2] / "data" / "ts20"


def _ts20_meta():
    refs = json.loads((TS20 / "all" / "refs.json").read_text())
    papers = json.loads((TS20 / "papers.json").read_text())
    pairs = json.loads((TS20 / "pairs.json").read_text())
    return refs, papers, pairs


def _ts20_source(key: str, ref: dict) -> str:
    if ref["paper"].startswith("old:"):
        return "old:inhouse" if key.startswith("DA-") else "old:boger"
    return ref["paper"]


def _ts20_groups():
    """Every benchmark TS, grouped by paper; members of a competing pair are tagged major/minor."""
    if not (TS20 / "all" / "refs.json").exists():
        return []
    refs, papers, pairs = _ts20_meta()
    role = {}
    for k, p in enumerate(pairs):
        for t in p["major"]:
            role[t] = f"pair {k + 1} major"
        for t in p["minor"]:
            role[t] = f"pair {k + 1} minor"
    groups: dict[str, list] = {}
    for key, ref in refs.items():
        src = _ts20_source(key, ref)
        name = ref.get("name") or key.split("__")[-1]
        label = f"{name}  ({role[key]})" if key in role else name
        groups.setdefault(src, []).append({"name": label, "path": f"ts20:{key}", "_sort": (key not in role, _natkey(name))})
    out = []
    for src in sorted(groups, key=lambda g: (g.startswith("old:"), g)):
        meta = papers.get(src, {})
        items = [{k: v for k, v in it.items() if k != "_sort"} for it in sorted(groups[src], key=lambda it: it["_sort"])]
        title = src.split("-", 1)[1] if not src.startswith("old:") else {"old:boger": "Boger/Houk azine cascade", "old:inhouse": "Diels-Alder (in-house)"}[src]
        out.append({"group": f"TS benchmark · {title} · {meta.get('rxn', '')}"[:90], "items": items})
    return out


def _ts20_example(key: str) -> dict:
    refs, papers, pairs = _ts20_meta()
    if key not in refs:
        raise HTTPException(404, "no such TS")
    ref = refs[key]
    text = (TS20 / "all" / ref["xyz"]).read_text()
    charge, mult = int(ref.get("charge", 0)), int(ref.get("mult", 1))  # explicit in refs.json; old set neutral singlets
    m = Molecule.from_xyz(text, charge=charge, mult=mult)
    for i, j in ref.get("pairs", []):
        m.bonds.pop((j, i), None)
        m.bonds[(min(i, j), max(i, j))] = 0.5  # forming/breaking bonds drawn as half bonds
    m.title = key.split("__")[-1]
    src = _ts20_source(key, ref)
    meta = dict(papers.get(src, {}))
    if src == "old:boger" and ref.get("step"):
        meta["rxn"] = f"{ref['step']} (amidine + azine cascade)"
    pair = None
    for k, p in enumerate(pairs):
        if key in p["major"] + p["minor"]:
            pair = {"n": k + 1, "step": p["step"], "role": "major" if key in p["major"] else "minor",
                    "major": [t.split("__")[-1] for t in p["major"]], "minor": [t.split("__")[-1] for t in p["minor"]],
                    "ddG": p["ddG"], "expt": p["expt"]}
    return {"molecule": m.to_json(), "comment": f"{m.title}: charge {charge}, multiplicity {mult} ({ref.get('charge_evidence', 'neutral model')})",
            "meta": meta, "pair": pair, "step": ref.get("step") if src.startswith("old:") else None}


def _natkey(s: str):
    import re

    return [int(t) if t.isdigit() else t for t in re.split(r"(\d+)", s)]


@app.post("/api/example")
def example(body: dict):
    if body["path"].startswith("ts20:"):
        return _ts20_example(body["path"][5:])
    rel = Path(body["path"])
    for root in (EXAMPLES.parent, REFS.parent):
        p = (root / rel).resolve()
        if p.is_file() and p.suffix == ".xyz" and (str(p).startswith(str(REFS)) or str(p).startswith(str(EXAMPLES))):
            text = p.read_text()
            comment = text.splitlines()[1] if len(text.splitlines()) > 1 else ""
            charge, mult = _charge_from_comment(comment)
            m = Molecule.from_xyz(text, charge=charge, mult=mult)
            m.title = p.stem
            return {"molecule": m.to_json(), "comment": comment}
    raise HTTPException(404, "no such example")


def _charge_from_comment(comment: str) -> tuple[int, int]:
    """Charge/multiplicity only when the comment states them explicitly ('charge 0', 'mult 1')."""
    import re

    c = re.search(r"charge[ =:]+(-?\d+)", comment, re.IGNORECASE)
    m = re.search(r"mult(?:iplicity)?[ =:]+(\d+)", comment, re.IGNORECASE)
    return (int(c.group(1)) if c else 0, int(m.group(1)) if m else 1)


# -- electronic structure ------------------------------------------------------------


@app.post("/api/singlepoint")
def singlepoint(body: dict):
    m = _mol(body["molecule"])
    s = _session(body.get("client"))
    t0 = time.time()
    r = s.compute(m, body.get("method", "GFN1-xTB"), body.get("solvent"))
    out = r.summary()
    out["seconds"] = round(time.time() - t0, 4)
    out["wbo"] = [{"i": i, "j": j, "order": round(o, 3)} for (i, j), o in r.bond_orders(0.1).items()]
    out["orbitals"] = live.orbital_table(r, body.get("window", 8))
    out["tracked"] = {k: {"index": t.index, "overlap": round(t.overlap, 3)}
                      for k, t in s.tracked.items()}
    out["gradient_norm"] = float(np.linalg.norm(r.gradient))
    return out


@app.post("/api/orbital")
def orbital(body: dict):
    """Isosurface meshes for one orbital. Tracks identity if the label was seen before."""
    m = _mol(body["molecule"])
    s = _session(body.get("client"))
    if body.get("recompute", True) or s.result is None:
        s.compute(m, body.get("method", "GFN1-xTB"), body.get("solvent"))
    label = body.get("label", "HOMO")
    t = s.resolve(label)
    meshes = live.isosurfaces(m, t.coeffs, iso=float(body.get("iso", 0.05)),
                              spacing=float(body.get("spacing", 0.3)),
                              max_points=int(body.get("max_points", 72)))
    r = s.result
    meshes.update({
        "label": label,
        "index": t.index,
        "overlap": round(t.overlap, 3),
        "method": r.method,
        **s.orbital_info(label, t),
    })
    if not label.upper().startswith(("IBO", "ANTI:")):
        meshes["atom_share"] = live.atom_contributions(r, m.numbers, t.index)
    return meshes


@app.post("/api/bond_orbitals")
def api_bond_orbitals(body: dict):
    """Bonding/antibonding orbitals of a selected bond (2 atoms), or lone pairs + bonds of 1 atom."""
    m = _mol(body["molecule"])
    atoms = [int(a) for a in body.get("atoms", [])]
    if len(atoms) not in (1, 2):
        raise HTTPException(400, "select one atom or one bond (two atoms)")
    s = _session(body.get("client"))
    if body.get("recompute", True) or s.result is None:
        s.compute(m, body.get("method", "GFN1-xTB"), body.get("solvent"))
    return {"orbitals": s.bond_orbitals(atoms), "method": s.result.method,
            "note": f"IBOs on {s.result.method} (IAO = orthogonalised minimal basis); antibonds are the orthogonal "
                    "two-hybrid combination (NBO construction); energies are Fock diagonals."}


@app.post("/api/donor_acceptor")
def api_donor_acceptor(body: dict):
    """NBO-style E(2) proxy between two shown orbitals (donor occupied, acceptor empty)."""
    s = _session(body.get("client"))
    if s.result is None:
        raise HTTPException(400, "no calculation yet")
    return s.donor_acceptor(body["donor"], body["acceptor"])


@app.post("/api/ibos")
def api_ibos(body: dict):
    """Intrinsic bond orbitals on the session method (IAO = orthogonalised minimal basis), labelled."""
    from labile.integrals import ibo_label

    m = _mol(body["molecule"])
    s = _session(body.get("client"))
    if body.get("recompute", True) or s.result is None:
        s.compute(m, body.get("method", "GFN1-xTB"), body.get("solvent"))
    ib = s.ibos()
    out = []
    for k in range(ib["C"].shape[1]):
        q = ib["q"][k]
        cen = (q[:, None] * m.coords).sum(0) / q.sum()
        out.append({"index": k, "label": ibo_label(q, m.symbols), "centroid": cen.round(3).tolist(),
                    "top": [[int(a), round(float(q[a]), 3)] for a in np.argsort(-q)[:3]]})
    return {"ibos": out, "method": s.result.method}


@app.post("/api/ibo_flow")
def ibo_flow(body: dict):
    """Electron flow between two geometries (e.g. the ends of an IRC): match IBOs by exact
    overlap, return the ones whose charge centroid moved most, as arrows (Knizia & Klein,
    Angew. Chem. 2015, but on xTB rather than DFT)."""
    from labile.integrals import cross_overlap, ibo_label, ibos

    m = _mol(body["molecule"])
    xa = np.array(body["from"])
    xb = np.array(body["to"])
    method = body.get("method", "GFN1-xTB")
    solvent = body.get("solvent")
    res = []
    sets = []
    for x in (xa, xb):
        mm = m.copy()
        mm.coords = x
        r = tb.singlepoint(mm, method, solvent)
        C, q = ibos(mm.numbers, x, r.coefficients[:, r.occupations > 0.5])
        sets.append((C, q))
    X = cross_overlap(m.numbers, xa, xb)
    O = np.abs(sets[0][0].T @ X @ sets[1][0])
    from scipy.optimize import linear_sum_assignment

    ri, cj = linear_sum_assignment(-O)
    for i, j in zip(ri, cj):
        qa, qb = sets[0][1][i], sets[1][1][j]
        # both centroids on one display geometry (the TS by default), so arrows mean "where the
        # pair goes in terms of atoms", not "where the atoms went"
        xd = np.array(body.get("display", m.coords.tolist()))
        ca = (qa[:, None] * xd).sum(0) / qa.sum()
        cb = (qb[:, None] * xd).sum(0) / qb.sum()
        # charge moved: half the L1 change in IAO charges
        moved = 0.5 * float(np.abs(qa - qb).sum())
        res.append({"from_label": ibo_label(qa, m.symbols), "to_label": ibo_label(qb, m.symbols),
                    "from": ca.round(3).tolist(), "to": cb.round(3).tolist(),
                    "moved": round(moved, 3), "overlap": round(float(O[i, j]), 3)})
    res.sort(key=lambda d: -d["moved"])
    return {"flow": res, "method": method}


@app.post("/api/untrack")
def untrack(body: dict):
    s = _session(body.get("client"))
    if body.get("label"):
        s.tracked.pop(body["label"], None)
    else:
        s.tracked.clear()
    return {"ok": True}


@app.post("/api/freq")
def freq(body: dict):
    m = _mol(body["molecule"])
    f = tsclean.frequencies(m, method=body.get("method", "GFN1-xTB"), solvent=body.get("solvent"))
    return f.to_json(nmodes=int(body.get("nmodes", 20)))


@app.post("/api/energy_rel")
def energy_rel(body: dict):
    a = tb.singlepoint(_mol(body["a"]), body.get("method", "GFN1-xTB"))
    b = tb.singlepoint(_mol(body["b"]), body.get("method", "GFN1-xTB"))
    return {"delta_kcal": (b.energy - a.energy) * HARTREE_TO_KCAL, "method": a.method}


# -- long jobs over websocket ----------------------------------------------------------


def _run_job(op: str, msg: dict, emit) -> dict:
    m = _mol(msg["molecule"])
    method = msg.get("method", "GFN1-xTB")
    solvent = msg.get("solvent")
    rs = _restraints(msg.get("restraints"))
    params = msg.get("params", {})
    every = max(1, int(params.get("stream_every", 1)))

    def cb(fr):
        if fr.step % every == 0:
            emit({"type": "frame", "step": fr.step, "coords": np.round(fr.coords, 4).tolist(),
                  "energy_hartree": fr.energy_hartree, "restraint_ev": fr.restraint_ev,
                  "fmax": fr.fmax, "method": fr.method})

    if op == "relax":
        res = tsclean.relax(m, rs, method=method, solvent=solvent,
                            fmax=float(params.get("fmax", 0.02)), callback=cb,
                            frozen=params.get("frozen"))
        res.mol.bonds = dict(m.bonds) if params.get("keep_bonds", True) else res.mol.bonds
        return res.to_json()
    if op == "clean":
        res = tsclean.quick_clean(m, rs, k=float(params.get("k", 10.0)),
                                  c=params.get("c"), method=method, solvent=solvent, callback=cb)
        return res.to_json()
    if op == "ffmin":
        # Minimize: partial-bond FF (MMFF94 + calibrated half-bond lengths + attack angles) on the
        # geometry on screen. On a molecule without partial bonds it is a plain MMFF clean-up.
        from labile import tsff

        t0 = time.time()
        x, info = tsff.minimize(m, m.coords)
        out = m.copy()
        out.coords = np.asarray(x)
        return {"molecule": out.to_json(), "converged": True, "seconds": round(time.time() - t0, 3),
                "method": info.get("ff", "MMFF94") if isinstance(info, dict) else "MMFF94",
                "note": "force-field geometry, no energy (press GFN TS for one)"}
    if op == "gfnts":
        # GFN TS: the ts20 benchmark protocol. GFN1 relax with every partial bond held at its
        # calibrated TS length (k = 30 eV/A^2), then a GFN2 single point for the energy.
        from labile import tsff

        partial = [(i, j) for (i, j), o in m.bonds.items() if 0 < o < tsff.PARTIAL_HI]
        held = [tsclean.Restraint("distance", (i, j), tsff.ts_length(m.numbers[i], m.numbers[j]), 30.0,
                                  "partial-bond") for i, j in partial]
        res = tsclean.relax(m, held + list(rs), method="GFN1-xTB", solvent=solvent, fmax=0.03,
                            max_steps=300, callback=cb)
        res.mol.bonds = dict(m.bonds)
        e2 = tb.singlepoint(res.mol, "GFN2-xTB", solvent).energy
        out = res.to_json()
        out.update({"energy_hartree": float(e2), "energy_gfn1": float(res.energy_hartree),
                    "method": "GFN2-xTB // GFN1-xTB restrained", "n_partial": len(partial),
                    "note": f"{len(partial)} partial bond(s) held at calibrated TS lengths; energy = GFN2 single point"})
        return out
    if op == "tsmin":
        # the TS-minimize button: drawing -> restrained minimum shaped like the DFT TS (labile.tsff)
        from labile import tsff

        r = tsff.ts_minimize(m, method=method, solvent=solvent,
                             n_conformers=int(params.get("n_conformers", 30)),
                             polish=int(params.get("polish", 3)), callback=cb)
        r["molecule"] = r["molecule"].to_json()
        return r
    if op == "sella":
        res = tsclean.sella_ts(m, method=method, solvent=solvent, callback=cb,
                               fmax=float(params.get("fmax", 0.01)))
        res.mol.bonds = dict(m.bonds)
        return res.to_json()
    if op == "guidedts":
        log: list[str] = []
        res = tsclean.guided_ts(m, rs, method=method, solvent=solvent, c=params.get("c"),
                                callback=cb, log=log, fallback_scan=params.get("fallback", True))
        out = res.to_json()
        f = tsclean.frequencies(res.mol, method=method, solvent=solvent)
        out["frequencies"] = f.to_json(nmodes=6)
        return out
    if op == "autots":
        log: list[str] = []
        res = tsclean.auto_ts(m, rs, method=method, solvent=solvent, c=params.get("c"),
                              callback=cb, log=log)
        out = res.to_json()
        out["profile"] = getattr(res, "profile", [])
        f = tsclean.frequencies(res.mol, method=method, solvent=solvent)
        out["frequencies"] = f.to_json(nmodes=6)
        return out
    if op == "scan":
        pairs = [tuple(p) for p in params["pairs"]]
        if "orders" in params:
            it = tsclean.scan_orders(m, pairs, params["orders"], method=method, solvent=solvent,
                                     user_restraints=rs)
        else:
            it = tsclean.scan_distances(m, pairs, params["distances"], method=method,
                                        solvent=solvent, user_restraints=rs)
        points = []
        for x, res in it:
            p = {"x": x, "energy_hartree": res.energy_hartree,
                 "coords": np.round(res.mol.coords, 4).tolist(), "method": res.method}
            points.append(p)
            emit({"type": "scanpoint", **p})
        return {"points": points, "method": method}
    if op == "freq":
        f = tsclean.frequencies(m, method=method, solvent=solvent)
        return f.to_json(nmodes=int(params.get("nmodes", 20)))
    if op == "irc":
        return tsclean.irc_lite(m, method=method, solvent=solvent)
    if op == "xtb_opt":
        return _xtb_subprocess(m, rs, params)
    raise ValueError(f"unknown op {op}")


def _xtb_subprocess(m: Molecule, rs, params) -> dict:
    """GFN-FF or GFN2 through the xtb binary with $constrain, in its own run directory."""
    import subprocess
    import uuid

    work = RUNS / f"ui-{uuid.uuid4().hex[:8]}"
    work.mkdir(parents=True)
    (work / "input.xyz").write_text(m.to_xyz())
    (work / "constrain.inp").write_text(xtb_input(m, rs))
    gfn = params.get("gfn", "ff")
    cmd = ["xtb", "input.xyz", "--opt", "--input", "constrain.inp", "--chrg", str(m.charge),
           "--uhf", str(m.uhf)]
    cmd += ["--gfnff"] if gfn == "ff" else ["--gfn", str(gfn)]
    t0 = time.time()
    p = subprocess.run(cmd, check=False, cwd=work, capture_output=True, text=True, timeout=600)
    (work / "xtb.out").write_text(p.stdout + p.stderr)
    opt = work / "xtbopt.xyz"
    if not opt.exists():
        raise RuntimeError(f"xtb failed in {work}")
    new = Molecule.from_xyz(opt.read_text(), charge=m.charge, mult=m.mult, perceive=False)
    new.bonds = dict(m.bonds)
    return {"molecule": new.to_json(), "seconds": round(time.time() - t0, 2),
            "method": "GFN-FF" if gfn == "ff" else f"GFN{gfn}-xTB", "workdir": str(work)}


@app.websocket("/ws")
async def ws(socket: WebSocket):
    await socket.accept()
    loop = asyncio.get_running_loop()
    try:
        while True:
            msg = json.loads(await socket.receive_text())
            op = msg.get("op")
            jid = msg.get("id")
            queue: asyncio.Queue = asyncio.Queue()

            def emit(d, _jid=jid, _queue=queue):
                d["id"] = _jid
                loop.call_soon_threadsafe(_queue.put_nowait, d)

            def work(_op=op, _msg=msg, _emit=emit):
                try:
                    t0 = time.time()
                    res = _run_job(_op, _msg, _emit)
                    res["seconds_total"] = round(time.time() - t0, 3)
                    _emit({"type": "done", "op": _op, "result": res})
                except Exception as exc:  # noqa: BLE001
                    _emit({"type": "error", "op": _op, "error": f"{type(exc).__name__}: {exc}",
                           "trace": traceback.format_exc()[-1500:]})

            threading.Thread(target=work, daemon=True).start()
            while True:
                d = await queue.get()
                # coalesce frames: if more frames are queued, skip to the latest
                if d.get("type") == "frame" and not queue.empty():
                    continue
                await socket.send_text(json.dumps(d))
                if d.get("type") in ("done", "error"):
                    break
    except WebSocketDisconnect:
        return


def serve(host: str = "127.0.0.1", port: int = 8771, open_browser: bool = True, reload: bool = False) -> None:
    import uvicorn

    url = f"http://{host}:{port}/"
    if open_browser:
        threading.Timer(1.0, lambda: _open(url)).start()
    print(f"labile: {url}")
    if reload:
        # Dev mode: restart the worker whenever a Python file under src/labile changes. Web assets
        # are served no-cache, so those only need a browser refresh.
        uvicorn.run("labile.server:app", host=host, port=port, log_level="warning",
                    reload=True, reload_dirs=[str(Path(__file__).parent)])
    else:
        uvicorn.run(app, host=host, port=port, log_level="warning")


def _open(url: str) -> None:
    # Under WSL, prefer the Windows browser.
    import shutil
    import subprocess

    if shutil.which("wslview"):
        subprocess.Popen(["wslview", url])
    elif shutil.which("cmd.exe"):
        subprocess.Popen(["cmd.exe", "/c", "start", url], stderr=subprocess.DEVNULL)
    else:
        webbrowser.open(url)
