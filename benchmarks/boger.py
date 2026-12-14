"""Boger/Houk formal-IEDDA benchmark for labile's TS builder.

Reference: Wu, Houk, Boger, Svatunek, JACS 2022, 144, 10921 (doi 10.1021/jacs.2c03726), SI
coordinates at M06-2X-D3/def2-TZVP/SMD(MeCN). See docs/refs/boger/README.md.

For each reference TS:

1. **Partial pairs.** Read the forming/breaking bonds off the reference TS itself: pairs with a
   GFN2 Wiberg order in [0.10, 0.80] that are stretched beyond 1.12x the covalent-radius sum.
2. **Cold start (what a user would do).** Take the TS graph *without* the partial pairs, embed it
   from scratch with RDKit ETKDG (no memory of the TS geometry), mark every partial pair at bond
   order 0.5 (the gesture default: drag +1, right-drag -0.5), run `tsclean.auto_ts`.
3. **Method ceiling.** Sella at the same level, started from the DFT TS. This is GFN2's own TS for
   that step, i.e. the best any GFN2-based builder could return. Separates method error from
   builder error.
4. **Score.** Symmetry-aware heavy-atom RMSD (RDKit GetBestRMS) to the DFT TS and to the GFN2
   ceiling TS; partial-pair distances vs DFT; imaginary mode count; wall time; GFN2 barrier vs
   the DFT electronic barrier from the SI energies (both from separated reactants).

Level for labile numbers: GFN2-xTB/ALPB(acetonitrile), matching the paper's SMD(MeCN).

    uv run python benchmarks/boger.py --iter 1 --note "baseline" [--only TS1,TS2] [-j 12]
"""

from __future__ import annotations

import argparse
import json
import os
import re
import sys
import time
import traceback
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, rdDetermineBonds, rdMolAlign

from labile import tsclean
from labile.elements import HARTREE_TO_KCAL, covalent_radius
from labile.engines import tb
from labile.molecule import Molecule

ROOT = Path(__file__).resolve().parents[1]
XYZ = ROOT / "docs" / "refs" / "boger" / "xyz"
OUT = ROOT / "benchmarks"
SOLVENT = "acetonitrile"
METHOD = "GFN2-xTB"

SYSTEMS = {
    "1+4c": ["1", "4c"],
    "3+4c": ["3", "4c"],
    "9+4c": ["9", "4c"],
    "2+4c": ["2", "4c"],
}
TS_SYSTEM = {
    **{t: "1+4c" for t in ["TS1", "TS2", "TS3", "TS4", "TS5", "TS6", "TS-S1", "TS-S2", "TS-S3"]},
    **{t: "3+4c" for t in ["TS10", "TS11", "TS12", "TS13", "TS14", "TS15", "TS16", "TS-S4", "TS-S5", "TS-S6"]},
    "TS-S7": "9+4c", "TS-S8": "9+4c", "TS-S9": "2+4c", "TS-S10": "2+4c",
}
STEP = {
    "TS1": "N-attack", "TS10": "N-attack", "TS-S7": "N-attack", "TS-S9": "N-attack",
    "TS2": "ring closure", "TS11": "ring closure", "TS-S8": "ring closure", "TS-S10": "ring closure",
    "TS3": "retro-DA N2 loss", "TS12": "retro-DA N2 loss",
    "TS4": "N2 loss (open)", "TS13": "N2 loss (open)",
    **{f"TS-S{k}": "N2 loss (open)" for k in range(1, 7)},
    "TS5": "proton transfer", "TS14": "proton transfer",
    "TS6": "6pi electrocyclization", "TS15": "6pi electrocyclization", "TS16": "6pi electrocyclization",
}


def read_ref(label: str) -> tuple[Molecule, dict]:
    text = (XYZ / f"{label}.xyz").read_text()
    comment = text.splitlines()[1]
    m = Molecule.from_xyz(text, charge=0, mult=1, perceive=False)
    meta = {"comment": comment}
    e = re.search(r"E=(-?\d+\.\d+)", comment)
    meta["E_dft"] = float(e.group(1)) if e else None
    g = re.search(r"dG_rel=(-?\d+\.\d+)", comment)
    meta["dG_rel"] = float(g.group(1)) if g else None
    return m, meta


def partial_pairs(m: Molecule) -> tuple[list[tuple[int, int]], dict]:
    """Forming/breaking bonds of a TS, read off the TS.

    A pair is partial if its GFN2 Wiberg order is in [0.15, 0.85], it is stretched beyond 1.12x
    the covalent-radius sum, it is shorter than 2.6 A, and it is not a 1,3 pair (two atoms sharing
    a strongly bonded neighbour) with a weak order, which is through-bond, not a bond.
    """
    r = tb.singlepoint(m, METHOD, SOLVENT)
    n = m.n
    w = r.wbo
    pairs = []
    for i in range(n):
        for j in range(i + 1, n):
            if not 0.15 <= w[i, j] <= 0.85:
                continue
            d = float(np.linalg.norm(m.coords[i] - m.coords[j]))
            rc = covalent_radius(int(m.numbers[i])) + covalent_radius(int(m.numbers[j]))
            if d > 2.6 or not (d > 1.12 * rc or (w[i, j] <= 0.72 and d > 1.05 * rc)):
                continue
            # 1,3 pair: some k is bonded (w >= 0.25) to both and both legs are shorter than i-j
            if any(w[i, k] >= 0.25 and w[j, k] >= 0.25
                   and np.linalg.norm(m.coords[i] - m.coords[k]) < d
                   and np.linalg.norm(m.coords[j] - m.coords[k]) < d
                   for k in range(n) if k not in (i, j)):
                continue
            pairs.append((i, j))
    graph = {}
    for i in range(n):
        for j in range(i + 1, n):
            if w[i, j] >= 0.5 and (i, j) not in pairs:
                graph[(i, j)] = float(w[i, j])
    return pairs, graph


def embed_graph(m: Molecule, graph: dict, seed: int = 7, params_stereo: bool = True) -> Molecule:
    """Fresh 3D structure for the precursor graph with the same atom order (ETKDG)."""
    rw = Chem.RWMol()
    for z in m.numbers:
        rw.AddAtom(Chem.Atom(int(z)))
    for (i, j) in graph:
        rw.AddBond(i, j, Chem.BondType.SINGLE)
    mol = rw.GetMol()
    conf = Chem.Conformer(m.n)
    for k, c in enumerate(m.coords):
        conf.SetAtomPosition(k, c.tolist())
    mol.AddConformer(conf, assignId=True)
    orders = {}
    try:
        rdDetermineBonds.DetermineBondOrders(mol, charge=0, allowChargedFragments=True)
        Chem.SanitizeMol(mol)
        for b in mol.GetBonds():
            orders[(min(b.GetBeginAtomIdx(), b.GetEndAtomIdx()), max(b.GetBeginAtomIdx(), b.GetEndAtomIdx()))] = b.GetBondTypeAsDouble()
    except Exception:  # noqa: BLE001
        mol = rw.GetMol()
        mol.UpdatePropertyCache(strict=False)
        Chem.FastFindRings(mol)
    if params_stereo:
        # A user's SMILES or 3D sketch carries E/Z and R/S; the cold start keeps that, and only that.
        try:
            Chem.AssignStereochemistryFrom3D(mol)
        except Exception:  # noqa: BLE001, S110 - unsanitizable graph: embed without stereo
            pass
    mol.RemoveAllConformers()
    ps = AllChem.ETKDGv3()
    ps.randomSeed = seed
    ps.useRandomCoords = True
    cid = AllChem.EmbedMolecule(mol, ps)
    if cid < 0:
        raise RuntimeError("ETKDG failed on precursor graph")
    try:
        AllChem.MMFFOptimizeMolecule(mol, maxIters=500)
    except Exception:  # noqa: BLE001, S110 - cold start keeps ETKDG coords if MMFF fails
        pass
    pos = mol.GetConformer().GetPositions()
    out = Molecule(m.numbers.copy(), pos, {}, 0, 1, "cold start")
    for k in graph:
        out.bonds[k] = float(orders.get(k, 1.0))
    # spread disconnected fragments apart so the start does not encode the TS
    frags = out.fragments()
    if len(frags) > 1:
        shift = 0.0
        for f in frags:
            c = out.coords[f] - out.coords[f].mean(0)
            out.coords[f] = c + [shift, 0, 0]
            shift += float(np.ptp(c[:, 0])) + 4.0
    return out


def core_atoms(m: Molecule, pairs, graph, depth: int = 1) -> list[int]:
    """Heavy atoms of the partial pairs plus their bonded heavy neighbours (the reaction centre)."""
    core = {a for p in pairs for a in p}
    for _ in range(depth):
        core |= {j for (i, j) in graph if i in core} | {i for (i, j) in graph if j in core}
    return sorted(a for a in core if m.numbers[a] > 1)


def kabsch_rmsd(a: Molecule, b: Molecule, idx) -> float:
    pa = a.coords[idx] - a.coords[idx].mean(0)
    pb = b.coords[idx] - b.coords[idx].mean(0)
    u, _, vt = np.linalg.svd(pa.T @ pb)
    d = np.sign(np.linalg.det(u @ vt))
    r = u @ np.diag([1, 1, d]) @ vt
    return float(np.sqrt(((pa @ r - pb) ** 2).sum(1).mean()))


def heavy_rmsd(a: Molecule, b: Molecule, graph_pairs) -> float:
    """Symmetry-aware heavy-atom RMSD with a shared graph (TS graph incl. partial pairs)."""
    heavy = [i for i, z in enumerate(a.numbers) if z > 1]
    idx = {i: k for k, i in enumerate(heavy)}

    def mk(m):
        rw = Chem.RWMol()
        for i in heavy:
            rw.AddAtom(Chem.Atom(int(m.numbers[i])))
        for (i, j) in graph_pairs:
            if i in idx and j in idx:
                rw.AddBond(idx[i], idx[j], Chem.BondType.SINGLE)
        mol = rw.GetMol()
        mol.UpdatePropertyCache(strict=False)
        conf = Chem.Conformer(len(heavy))
        for k, i in enumerate(heavy):
            conf.SetAtomPosition(k, m.coords[i].tolist())
        mol.AddConformer(conf, assignId=True)
        return mol

    try:
        return float(rdMolAlign.GetBestRMS(mk(a), mk(b), maxMatches=2000))
    except Exception:  # noqa: BLE001
        pa = a.coords[heavy] - a.coords[heavy].mean(0)
        pb = b.coords[heavy] - b.coords[heavy].mean(0)
        u, _, vt = np.linalg.svd(pa.T @ pb)
        d = np.sign(np.linalg.det(u @ vt))
        r = u @ np.diag([1, 1, d]) @ vt
        return float(np.sqrt(((pa @ r - pb) ** 2).sum(1).mean()))


_REACT_CACHE: dict[str, float] = {}


def reactant_energy(name: str) -> tuple[float, float | None]:
    """GFN2/ALPB energy of a GFN2-relaxed reactant, and its DFT E from the SI comment."""
    m, meta = read_ref(name)
    m.perceive_bonds()
    if name not in _REACT_CACHE:
        r = tsclean.relax(m, [], method=METHOD, solvent=SOLVENT, fmax=0.01)
        _REACT_CACHE[name] = r.energy_hartree
    return _REACT_CACHE[name], meta["E_dft"]


def run_one(label: str, params: dict) -> dict:
    t_all = time.time()
    ref, meta = read_ref(label)
    res: dict = {"label": label, "step": STEP.get(label, "?"), "system": TS_SYSTEM.get(label)}
    pairs, graph = partial_pairs(ref)
    res["pairs"] = [[i, j] for i, j in pairs]
    res["pair_desc"] = [
        f"{ref.symbols[i]}{i + 1}-{ref.symbols[j]}{j + 1} {np.linalg.norm(ref.coords[i] - ref.coords[j]):.2f}"
        for i, j in pairs
    ]
    full_graph = list(graph) + pairs
    ref_d = np.array([np.linalg.norm(ref.coords[i] - ref.coords[j]) for i, j in pairs])
    if not pairs:
        res["error"] = "no partial pairs detected"
        return res

    # method ceiling: GFN2 TS started from the DFT TS
    ceil = None
    cache = OUT / "runs" / "ceiling"
    cj, cx = cache / f"{label}.json", cache / f"{label}.xyz"
    if params.get("ceiling", True) and cj.exists() and cx.exists():
        # The ceiling depends only on the reference and GFN2/ALPB, so it is computed once.
        res["ceiling"] = json.loads(cj.read_text())
        cm = Molecule.from_xyz(cx.read_text(), charge=ref.charge, mult=ref.mult, perceive=False)
        ceil = (tsclean.OptResult(cm, converged=True, energy_hartree=res["ceiling"]["E"])
                if res["ceiling"].get("E") else None)
    elif params.get("ceiling", True):
        try:
            c0 = ref.copy()
            c0.bonds = {**graph, **{p: 0.5 for p in pairs}}
            ceil = tsclean.sella_ts(c0, method=METHOD, solvent=SOLVENT, fmax=0.01, steps=400)
            fc = tsclean.frequencies(ceil.mol, method=METHOD, solvent=SOLVENT)
            res["ceiling"] = {
                "converged": ceil.converged,
                "n_imag": fc.n_imaginary,
                "imag": float(fc.wavenumbers[0]) if len(fc.wavenumbers) else None,
                "rmsd_to_dft": heavy_rmsd(ceil.mol, ref, full_graph),
                "core_rmsd_to_dft": kabsch_rmsd(ceil.mol, ref, core_atoms(ref, pairs, graph)),
                "pair_d": [float(np.linalg.norm(ceil.mol.coords[i] - ceil.mol.coords[j])) for i, j in pairs],
                "E": ceil.energy_hartree,
            }
            cache.mkdir(parents=True, exist_ok=True)
            cj.write_text(json.dumps(res["ceiling"]))
            cx.write_text(ceil.mol.to_xyz(f"{label} GFN2 ceiling"))
        except Exception as exc:  # noqa: BLE001
            res["ceiling"] = {"error": f"{type(exc).__name__}: {exc}"}

    # cold start through the same pipeline the UI's Auto TS button runs
    t0 = time.time()
    try:
        start = embed_graph(ref, graph, seed=params.get("seed", 7), params_stereo=params.get("stereo", True))
        for i, j in pairs:
            start.set_bond(i, j, params.get("order", 0.5))
        res["start_rmsd_to_dft"] = heavy_rmsd(start, ref, full_graph)
        log: list[str] = []
        if params.get("pipeline", "guided") == "guided":
            ts = tsclean.guided_ts(start, [], method=METHOD, solvent=SOLVENT, c=params.get("c"),
                                   log=log, fallback_scan=params.get("fallback", True))
        else:
            ts = tsclean.auto_ts(start, [], method=METHOD, solvent=SOLVENT, c=params.get("c"),
                                 log=log, n_scan=params.get("n_scan", 12),
                                 scan_from=params.get("scan_from", 0.5), scan_to=params.get("scan_to", -0.6))
        f = tsclean.frequencies(ts.mol, method=METHOD, solvent=SOLVENT)
        d = np.array([np.linalg.norm(ts.mol.coords[i] - ts.mol.coords[j]) for i, j in pairs])
        res["cold"] = {
            "seconds": time.time() - t0,
            "converged": ts.converged,
            "n_imag": f.n_imaginary,
            "imag": float(f.wavenumbers[0]) if len(f.wavenumbers) else None,
            "rmsd_to_dft": heavy_rmsd(ts.mol, ref, full_graph),
            "rmsd_to_ceiling": heavy_rmsd(ts.mol, ceil.mol, full_graph) if ceil else None,
            "core_rmsd_to_dft": kabsch_rmsd(ts.mol, ref, core_atoms(ref, pairs, graph)),
            "core_rmsd_to_ceiling": kabsch_rmsd(ts.mol, ceil.mol, core_atoms(ref, pairs, graph)) if ceil else None,
            "pair_d": d.tolist(),
            "pair_mae_vs_dft": float(np.abs(d - ref_d).mean()),
            "E": ts.energy_hartree,
            "log": log,
        }
        (OUT / "runs" / params["iter_dir"]).mkdir(parents=True, exist_ok=True)
        (OUT / "runs" / params["iter_dir"] / f"{label}.xyz").write_text(
            ts.mol.to_xyz(f"{label} labile cold-start TS {METHOD}/ALPB({SOLVENT}) E={ts.energy_hartree:.8f}"))
    except Exception as exc:  # noqa: BLE001
        res["cold"] = {"error": f"{type(exc).__name__}: {exc}", "trace": traceback.format_exc()[-800:],
                       "seconds": time.time() - t0}

    # barriers from separated reactants (electronic), both methods
    try:
        sysname = TS_SYSTEM[label]
        e_gfn, e_dft = 0.0, 0.0
        natoms = 0
        for name in SYSTEMS[sysname]:
            g, dd = reactant_energy(name)
            e_gfn += g
            e_dft += dd
            natoms += read_ref(name)[0].n
        if natoms == ref.n + 2:  # N2 has left
            g, dd = reactant_energy("N2")
            e_gfn -= g
            e_dft -= dd
        res["dE_dft"] = (meta["E_dft"] - e_dft) * HARTREE_TO_KCAL
        if "cold" in res and "E" in res["cold"]:
            res["dE_gfn_cold"] = (res["cold"]["E"] - e_gfn) * HARTREE_TO_KCAL
        if ceil:
            res["dE_gfn_ceiling"] = (ceil.energy_hartree - e_gfn) * HARTREE_TO_KCAL
    except Exception as exc:  # noqa: BLE001
        res["barrier_error"] = str(exc)
    res["dG_rel_dft"] = meta["dG_rel"]
    res["seconds_total"] = time.time() - t_all
    return res


def ceiling_valid(r: dict) -> bool:
    """GFN2 has this saddle: Sella from the DFT TS keeps 1 imaginary mode and stays near it."""
    ce = r.get("ceiling", {})
    return ce.get("n_imag") == 1 and ce.get("core_rmsd_to_dft", 9) < 0.35


def category(r: dict, tol_d: float = 0.20, tol_core: float = 0.30) -> str:
    """'ok' | 'fail' | 'no-gfn2-ts' (method limit: GFN2 has no such saddle; scored vs DFT only)."""
    c = r.get("cold", {})
    if "error" in c:
        return "fail"
    if not ceiling_valid(r):
        return "no-gfn2-ts"
    ref = r["ceiling"]["pair_d"]
    if (c.get("n_imag") == 1 and max(abs(a - b) for a, b in zip(c["pair_d"], ref)) < tol_d
            and (c.get("core_rmsd_to_ceiling") or 9) < tol_core):
        return "ok"
    return "fail"


def success(r: dict) -> bool:
    return category(r) == "ok"


def report(results: list[dict], iter_no: int, note: str, params: dict) -> str:
    lines = [f"## Iteration {iter_no} — {time.strftime('%Y-%m-%d %H:%M')} — {note}", "",
             (f"Params: `{json.dumps({k: v for k, v in params.items() if k != 'iter_dir'})}`. Level for all labile "
             f"numbers: {METHOD}/ALPB({SOLVENT}). Reference: M06-2X-D3/def2-TZVP/SMD(MeCN)."), "",
             "| TS | step | partial pairs (DFT Å) | labile pairs (Å) | GFN2-TS pairs (Å) | nimag | core RMSD→DFT | core RMSD→GFN2 TS | heavy RMSD→DFT | ceiling nimag / core RMSD→DFT | ΔE DFT | ΔE GFN2 | s | result |",
             "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
    ok = 0
    for r in results:
        c = r.get("cold", {})
        ce = r.get("ceiling", {})
        good = success(r)
        ok += good
        f = lambda x, n=2: "—" if x is None else f"{x:.{n}f}"
        cat = category(r)
        lines.append(
            f"| {r['label']} | {r['step']} | {'; '.join(r.get('pair_desc', []))} | "
            f"{' / '.join(f'{x:.2f}' for x in c.get('pair_d', []))} | "
            f"{' / '.join(f'{x:.2f}' for x in ce.get('pair_d', []))} | "
            f"{c.get('n_imag', 'ERR')} | {f(c.get('core_rmsd_to_dft'))} | {f(c.get('core_rmsd_to_ceiling'))} | "
            f"{f(c.get('rmsd_to_dft'))} | {ce.get('n_imag', 'ERR')} / {f(ce.get('core_rmsd_to_dft'))} | "
            f"{f(r.get('dE_dft'), 1)} | {f(r.get('dE_gfn_cold'), 1)} | {f(c.get('seconds'), 0)} | "
            f"{ {'ok': '✅', 'fail': '❌', 'no-gfn2-ts': '⚪ no GFN2 TS'}[cat] } |")
    n = len(results)
    cold_ok = [r for r in results if "error" not in r.get("cold", {"error": 1})]
    rm = [r["cold"]["rmsd_to_dft"] for r in cold_ok]
    ceil_rm = [r["ceiling"]["rmsd_to_dft"] for r in results if "rmsd_to_dft" in r.get("ceiling", {})]
    dd = [(r["dE_gfn_cold"] - r["dE_dft"]) for r in results if r.get("dE_gfn_cold") is not None and r.get("dE_dft") is not None]
    nvalid = sum(ceiling_valid(r) for r in results)
    core = [r["cold"]["core_rmsd_to_dft"] for r in results if "core_rmsd_to_dft" in r.get("cold", {})]
    lines += ["",
              (f"**Success {ok}/{nvalid}** where GFN2 has the saddle ({n - nvalid} of {n} steps have no "
              f"GFN2/ALPB saddle near the DFT TS: Sella from the DFT TS loses it; those are a method "
              f"limit and are not counted). Success = 1 imaginary mode, every partial pair within "
              f"0.20 Å and reaction-centre RMSD < 0.30 Å of GFN2's own TS (Sella from DFT TS)."),
              f"Median reaction-centre RMSD→DFT {np.median(core):.2f} Å (all {len(core)})." if core else "",
              f"Median cold RMSD→DFT {np.median(rm):.2f} Å; median ceiling RMSD→DFT {np.median(ceil_rm):.2f} Å "
              f"(the floor set by GFN2 itself). Barrier error GFN2−DFT (electronic, from separated reactants): "
              f"mean {np.mean(dd):+.1f}, MAE {np.mean(np.abs(dd)):.1f} kcal/mol over {len(dd)}." if rm and ceil_rm and dd else "",
              f"Mean wall time per TS (cold start, 1 core): {np.mean([r['cold']['seconds'] for r in cold_ok]):.0f} s." if cold_ok else "",
              ""]
    errs = [f"- {r['label']}: {r['cold'].get('error')}" for r in results if "error" in r.get("cold", {})]
    if errs:
        lines += ["Errors:", *errs, ""]
    return "\n".join(lines)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--iter", type=int, required=True)
    ap.add_argument("--note", default="")
    ap.add_argument("--only", default="")
    ap.add_argument("-j", type=int, default=12)
    ap.add_argument("--order", type=float, default=0.5)
    ap.add_argument("--c", type=float, default=None)
    ap.add_argument("--no-ceiling", action="store_true")
    ap.add_argument("--seed", type=int, default=7)
    ap.add_argument("--pipeline", default="guided", choices=["guided", "scan"])
    ap.add_argument("--no-fallback", action="store_true")
    ap.add_argument("--no-stereo", action="store_true", help="cold start ignores E/Z and R/S of the reference")
    args = ap.parse_args()
    labels = args.only.split(",") if args.only else list(TS_SYSTEM)
    params = {"order": args.order, "c": args.c, "ceiling": not args.no_ceiling, "seed": args.seed,
              "pipeline": args.pipeline, "fallback": not args.no_fallback,
              "stereo": not args.no_stereo,
              "iter_dir": f"iter{args.iter:02d}"}
    results = []
    with ProcessPoolExecutor(max_workers=args.j) as ex:
        futs = {ex.submit(run_one, lab, params): lab for lab in labels}
        for fu in as_completed(futs):
            lab = futs[fu]
            try:
                r = fu.result()
            except Exception as exc:  # noqa: BLE001
                r = {"label": lab, "cold": {"error": str(exc)}}
            results.append(r)
            c = r.get("cold", {})
            print(f"{lab:7s} nimag={c.get('n_imag')} rmsd={c.get('rmsd_to_dft')} t={c.get('seconds')} {c.get('error', '')}",
                  flush=True)
    order = {lab: k for k, lab in enumerate(labels)}
    results.sort(key=lambda r: order[r["label"]])
    d = OUT / "runs" / params["iter_dir"]
    d.mkdir(parents=True, exist_ok=True)
    (d / "results.json").write_text(json.dumps(results, indent=1, default=float))
    text = report(results, args.iter, args.note, params)
    log = OUT / "LOG.md"
    if not log.exists():
        log.write_text("# labile benchmark log: Boger/Houk formal-IEDDA TSs\n\n"
                       "Each iteration appends a section. Newest at the bottom. See benchmarks/boger.py "
                       "for the protocol.\n\n")
    with log.open("a") as fh:
        fh.write(text + "\n")
    print(text)


if __name__ == "__main__":
    sys.exit(main())
