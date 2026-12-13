"""Textbook drawing -> lobile TS structure, scored against the published DFT TS.

Terms (docs/NIGHT-PLAN.md):
  textbook drawing   graph + float bond orders (forming/breaking 0.5, delocalised 1.5, the rest
                     rounded) + configuration labels + charge/multiplicity. NO coordinates.
  lobile TS structure  what the TS-minimize button returns for the drawing: a restrained
                     minimum shaped like the TS, not a saddle.
  DFT TS             the authors' optimised saddle (the reference).

The benchmark plays the chemist: it reads the drawing off the published TS, as one reads it off
the paper's scheme (rounded GFN1 Wiberg orders; pairs from refs.json set to 0.5; wedges and
face as labels), then throws the coordinates away. `Drawing` has no coordinate field, and the
test in tests/test_textbook.py checks the output does not change when the reference is rotated.

Configuration labels:
  stereo  RDKit chiral tags and bond stereo of the non-partial graph (the wedges), enforced
          during embedding.
  face    parity of every tetrahedral-to-be centre over the FULL graph, half bonds included
          (sign of the chirality volume of its first four neighbours). At a forming bond this is
          the new stereocentre, so it encodes endo/exo, the attacked face, ax/eq. Embedded
          conformers are filtered to those whose face labels match; the drawing says which face.
  Neither says chair or boat, s-cis or s-trans: conformation is the engine's job.

Engines (the minimize button):
  M0  embed (labels) -> first face-matching conformer -> quick_clean (Pauling-restrained GFN1)
  M1  embed 12 -> face-matching ones scored by GFN1 + restraint energy -> quick_clean best 3 -> keep
      the lowest (tsclean.guided_ts's front half, no saddle search)
  M0c M0 with the calibrated half-bond lengths (lobile.tsff.ts_length) and k = 30 eV/A^2
  M2  partial-bond force field (lobile.tsff): MMFF94 + half-bond + approach-angle terms, no QM
  M3  M2 then <= 80 steps of GFN1 under the calibrated restraints
  M2e M2 on 30 face-matched conformers, keep the lowest GFN1 single point (real-time candidate)
  M4  M2e, then the M3 polish on the best 3; keep the lowest GFN1 energy
  dft no engine: GFN1 single point at the DFT TS (separates wrong structure from wrong method)

Every structure gets E = GFN1-xTB electronic energy, gas phase, of the returned geometry
(unrestrained single point). That is the "instant energy" of measurement 2.

    python textbook.py refs.json ENGINE out.jsonl [-j 16] [--only a,b]
"""
from __future__ import annotations

import argparse
import json
import os
import time
import traceback
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import dataclass, field
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np  # noqa: E402

METHOD = "GFN1-xTB"
GRAPH = os.environ.get("TB_GRAPH", "both")  # embedding graph: drawn | product | both
HARTREE_KCAL = 627.509474


def kabsch(a, b):
    """RMSD after best superposition, reflection allowed (no chiral environment in these models;
    diastereomers still differ)."""
    pa, pb = a - a.mean(0), b - b.mean(0)
    best = np.inf
    for m in (np.eye(3), np.diag([1.0, 1.0, -1.0])):
        q = pa @ m
        u, _, vt = np.linalg.svd(q.T @ pb)
        r = u @ np.diag([1, 1, np.sign(np.linalg.det(u @ vt))]) @ vt
        best = min(best, float(np.sqrt(((q @ r - pb) ** 2).sum(1).mean())))
    return best


def drawn_order(w):
    if w < 0.6:
        return None
    if w < 1.3:
        return 1.0
    if w < 1.7:
        return 1.5
    if w < 2.4:
        return 2.0
    return 3.0


# -- labels ----------------------------------------------------------------------------


def _ranks(numbers, bonds, iters=8):
    """Weisfeiler-Lehman colours over the drawn graph: equal colour = symmetry-equivalent for the
    purpose of skipping non-stereogenic centres (CH2, CMe2)."""
    n = len(numbers)
    nb = [[] for _ in range(n)]
    for (i, j), o in bonds.items():
        nb[i].append((j, o))
        nb[j].append((i, o))
    col = [str(int(z)) for z in numbers]
    for _ in range(iters):
        col = [col[i] + "|" + ",".join(sorted(f"{col[j]}:{o:g}" for j, o in nb[i])) for i in range(n)]
        uniq = {c: k for k, c in enumerate(sorted(set(col)))}
        col = [str(uniq[c]) for c in col]
    return [int(c) for c in col], nb


def face_labels(numbers, bonds, x) -> dict[int, int]:
    """Parity (+1/-1) of every centre with >= 4 drawn neighbours, half bonds included, whose
    neighbours are pairwise inequivalent. Pure labels: invariant to rotation and translation."""
    ranks, nb = _ranks(numbers, bonds)
    out = {}
    for c in range(len(numbers)):
        nbs = sorted(j for j, _ in nb[c])
        if len(nbs) < 4:
            continue
        if not any(o < 0.75 for _, o in nb[c]):
            continue  # only centres touched by a half bond: the rest is in `stereo`
        if len({ranks[j] for j in nbs}) < len(nbs):
            continue
        a, b, c3, d = (x[k] for k in nbs[:4])
        m = np.array([a - d, b - d, c3 - d])
        v = np.linalg.det(m) / max(1e-9, np.prod(np.linalg.norm(m, axis=1)))
        if abs(v) > 0.1:
            out[c] = int(np.sign(v))
    return out


def face_match(labels: dict[int, int], numbers, bonds, x) -> float:
    if not labels:
        return 1.0
    got = face_labels(numbers, bonds, x)
    return sum(got.get(k) == v for k, v in labels.items()) / len(labels)


# -- the drawing -----------------------------------------------------------------------


@dataclass
class Drawing:
    numbers: list[int]
    bonds: dict[tuple[int, int], float]
    charge: int
    mult: int
    stereo: dict = field(default_factory=dict)  # wedges on the non-partial graph
    face: dict[int, int] = field(default_factory=dict)  # parity at half-bond centres
    pairs: list[tuple[int, int]] = field(default_factory=list)
    breaking: list[tuple[int, int]] = field(default_factory=list)  # the scheme's arrows; the rest form

    def molecule(self):
        from lobile.molecule import Molecule

        return Molecule(np.array(self.numbers), np.zeros((len(self.numbers), 3)), dict(self.bonds),
                        self.charge, self.mult)


def ref_molecule(ref, base: Path):
    from lobile.molecule import Molecule

    p = Path(ref["xyz"])
    if not p.is_absolute():
        p = base / p
    if not p.exists():
        p = base / "refs" / p.name
    return Molecule.from_xyz(p.read_text(), charge=int(ref.get("charge", 0)),
                             mult=int(ref.get("mult", 1)), perceive=False)


def draw(ref_mol, pairs) -> Drawing:
    """Read the textbook drawing off a reference structure. The coordinates are used here and only
    here, to read bond orders and configuration labels, as a chemist reads them off a figure."""
    from lobile.embed import stereo_tags
    from lobile.engines import tb

    r = tb.singlepoint(ref_mol, METHOD)
    bonds = {}
    for (i, j), w in r.bond_orders(0.3).items():
        o = drawn_order(w)
        if o:
            bonds[(i, j)] = o
    pairs = [tuple(sorted(map(int, p))) for p in pairs]
    for p in pairs:
        bonds[p] = 0.5
    m = ref_mol.copy()
    m.bonds = bonds
    breaking = [p for p in pairs if r.wbo[p[0], p[1]] >= 0.45]
    return Drawing([int(z) for z in ref_mol.numbers], bonds, ref_mol.charge, ref_mol.mult,
                   stereo_tags(m), face_labels(ref_mol.numbers, bonds, ref_mol.coords), pairs,
                   breaking)


# -- engines ---------------------------------------------------------------------------


def _targets(d: Drawing):
    from lobile.tsclean import pauling_distance

    return {p: pauling_distance(d.numbers[p[0]], d.numbers[p[1]], d.bonds[p]) for p in d.pairs}


def _targets_cal(d: Drawing):
    from lobile.tsff import ts_length

    return {p: ts_length(d.numbers[p[0]], d.numbers[p[1]]) for p in d.pairs}


def _candidates(d: Drawing, n: int, seed: int, targets=None):
    from lobile.embed import ts_conformers

    confs = ts_conformers(d.molecule(), targets or _targets(d), n=n, seed=seed, stereo=d.stereo,
                          graph=GRAPH)
    if not confs:
        raise RuntimeError("embedding produced no conformer")
    scored = [(face_match(d.face, d.numbers, d.bonds, x), k, x) for k, x in enumerate(confs)]
    top = max(s for s, _, _ in scored)
    return [x for s, _, x in scored if s == top], top, len(confs)


def m0(d: Drawing, seed=0xC0FFEE):
    from lobile import tsclean

    cands, fm, ncf = _candidates(d, 12, seed)
    mol = d.molecule()
    mol.coords = cands[0]
    res = tsclean.quick_clean(mol, method=METHOD)
    return res.mol.coords, {"face_match_embed": fm, "n_conf": ncf, "n_face_ok": len(cands),
                            "converged": bool(res.converged)}


def m1(d: Drawing, seed=0xC0FFEE, n_clean=3):
    from lobile import tsclean
    from lobile.engines import tb

    cands, fm, ncf = _candidates(d, 12, seed)
    mol = d.molecule()
    rs = tsclean.partial_bond_restraints(mol, k=10.0)
    calc = tb.calculator_for(mol, METHOD)
    ev = 27.211386
    scored = []
    for x in cands:
        try:
            scored.append((calc.compute(x).energy * ev + tsclean.restraint_energy_forces(rs, x)[0], x))
        except Exception:  # noqa: BLE001, S112
            continue
    scored.sort(key=lambda t: t[0])
    best = None
    for _, x in scored[:n_clean]:
        trial = mol.copy()
        trial.coords = np.array(x)
        res = tsclean.quick_clean(trial, method=METHOD)
        s = res.energy_hartree * ev + tsclean.restraint_energy_forces(rs, res.mol.coords)[0]
        if best is None or s < best[0]:
            best = (s, res)
    return best[1].mol.coords, {"face_match_embed": fm, "n_conf": ncf, "n_face_ok": len(cands),
                                "n_cleaned": min(n_clean, len(scored)),
                                "converged": bool(best[1].converged)}


K_CAL = 30.0  # eV/A^2, three times quick_clean's default: GFN1 pulled 0.5 bonds ~0.1 A short at 10


def _cal_restraints(d: Drawing):
    from lobile.tsclean import Restraint

    return [Restraint("distance", p, t, K_CAL, "partial-bond") for p, t in _targets_cal(d).items()]


def m0c(d: Drawing, seed=0xC0FFEE):
    """M0 with calibrated half-bond lengths (tsff.ts_length) and a stiffer restraint."""
    from lobile import tsclean

    cands, fm, ncf = _candidates(d, 12, seed, _targets_cal(d))
    mol = d.molecule()
    mol.coords = cands[0]
    res = tsclean.relax(mol, _cal_restraints(d), method=METHOD, fmax=0.03, max_steps=300)
    return res.mol.coords, {"face_match_embed": fm, "n_conf": ncf, "n_face_ok": len(cands),
                            "converged": bool(res.converged)}


def m2(d: Drawing, seed=0xC0FFEE):
    """Partial-bond force field only: no quantum chemistry."""
    from lobile import tsff

    cands, fm, ncf = _candidates(d, 12, seed, _targets_cal(d))
    mol = d.molecule()
    x, info = tsff.minimize(mol, cands[0], _targets_cal(d))
    # the FF can flip a face; prefer the first candidate that keeps it
    if face_match(d.face, d.numbers, d.bonds, x) < 1.0:
        for c in cands[1:4]:
            x2, info2 = tsff.minimize(mol, c, _targets_cal(d))
            if face_match(d.face, d.numbers, d.bonds, x2) == 1.0:
                x, info = x2, info2
                break
    info.update({"face_match_embed": fm, "n_conf": ncf, "n_face_ok": len(cands)})
    return x, info


def m3(d: Drawing, seed=0xC0FFEE):
    """M2, then a short GFN1 polish under the calibrated restraints."""
    from lobile import tsclean

    x, info = m2(d, seed)
    mol = d.molecule()
    mol.coords = x
    res = tsclean.relax(mol, _cal_restraints(d), method=METHOD, fmax=0.05, max_steps=80)
    info["converged"] = bool(res.converged)
    return res.mol.coords, info


def _ff_ensemble(d: Drawing, n: int, seed):
    """FF-minimise up to n face-matched conformers, rank by GFN1 single point (unrestrained)."""
    from lobile import tsff
    from lobile.engines import tb

    cands, fm, ncf = _candidates(d, n, seed, _targets_cal(d))
    mol = d.molecule()
    calc = tb.calculator_for(mol, METHOD)
    ranked = []
    for c in cands:
        x, _ = tsff.minimize(mol, c, _targets_cal(d))
        if face_match(d.face, d.numbers, d.bonds, x) < 1.0:
            continue
        try:
            ranked.append((calc.compute(x).energy, x))
        except Exception:  # noqa: BLE001, S112
            continue
    if not ranked:  # every FF result flipped a face: fall back to the plain FF on the first
        x, _ = tsff.minimize(mol, cands[0], _targets_cal(d))
        ranked = [(calc.compute(x).energy, x)]
    ranked.sort(key=lambda t: t[0])
    return ranked, {"face_match_embed": fm, "n_conf": ncf, "n_face_ok": len(cands), "n_ranked": len(ranked)}


def m2e(d: Drawing, seed=0xC0FFEE):
    """Real-time candidate: FF on 30 conformers, keep the lowest GFN1 single point. No QM optimisation."""
    ranked, info = _ff_ensemble(d, 30, seed)
    return ranked[0][1], info


def m4(d: Drawing, seed=0xC0FFEE, n_polish=3):
    """M2e, then the best n_polish get the M3 polish; keep the lowest GFN1 energy."""
    from lobile import tsclean

    ranked, info = _ff_ensemble(d, 30, seed)
    best = None
    for _, x in ranked[:n_polish]:
        mol = d.molecule()
        mol.coords = x
        res = tsclean.relax(mol, _cal_restraints(d), method=METHOD, fmax=0.05, max_steps=80)
        if best is None or res.energy_hartree < best.energy_hartree:
            best = res
    info["converged"] = bool(best.converged)
    return best.mol.coords, info


def m4g(d: Drawing, seed=0xC0FFEE, n_polish=3):
    """M4 with the spectator-topology guard (tsff.topology_changed) on FF candidates and on the
    polished structures; falls back to unguarded if nothing passes. This is what ts_minimize ships."""
    from lobile import tsclean, tsff

    ranked, info = _ff_ensemble(d, 30, seed)
    mol0 = d.molecule()
    good = [r for r in ranked if not tsff.topology_changed(mol0.numbers, mol0.bonds, r[1])]
    info["n_guard_ok"] = len(good)
    pol = []
    for _, x in (good or ranked)[:n_polish]:
        mol = d.molecule()
        mol.coords = x
        pol.append(tsclean.relax(mol, _cal_restraints(d), method=METHOD, fmax=0.05, max_steps=80))
    clean = [r for r in pol if not tsff.topology_changed(mol0.numbers, mol0.bonds, r.mol.coords)]
    best = min(clean or pol, key=lambda r: r.energy_hartree)
    info["converged"] = bool(best.converged)
    info["topology_changed"] = tsff.topology_changed(mol0.numbers, mol0.bonds, best.mol.coords)
    return best.mol.coords, info


def _diabats(d: Drawing):
    """Reactant and product graphs from the drawing alone: forming pairs absent/present, breaking
    pairs present/absent, integer orders by RDKit's xyz2mol assignment on connectivity + charge."""
    from rdkit import Chem
    from rdkit.Chem import rdDetermineBonds

    brk = set(d.breaking)
    out = []
    for side in ("R", "P"):
        m = Chem.RWMol()
        for z in d.numbers:
            m.AddAtom(Chem.Atom(int(z)))
        for (i, j), o in d.bonds.items():
            if o >= 0.75:
                m.AddBond(int(i), int(j), Chem.BondType.SINGLE)
            elif ((i, j) in brk) == (side == "R"):
                m.AddBond(int(i), int(j), Chem.BondType.SINGLE)
        m = m.GetMol()
        # RDKit wants a conformer present; the assignment itself reads only connectivity + charge
        m.AddConformer(Chem.Conformer(m.GetNumAtoms()), assignId=True)
        rdDetermineBonds.DetermineBondOrders(m, charge=d.charge, allowChargedFragments=True)
        Chem.SanitizeMol(m)
        out.append(m)
    return out


def seam(d: Drawing, seed=0xC0FFEE):
    """Prior art: Jensen's SEAM on MMFF94 diabats built from the drawing (offset 0, nothing fitted).
    Start = the same embedded conformer M2 starts from."""
    import sys

    from scipy.optimize import minimize

    sys.path.insert(0, str(Path(__file__).resolve().parent))
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "methods"))
    from evb_calc import SeamObjective

    cands, fm, ncf = _candidates(d, 12, seed, _targets_cal(d))
    obj = SeamObjective(*_diabats(d), de_p=0.0, k=50.0)
    res = minimize(lambda v: obj(v.reshape(-1, 3))[:2], np.asarray(cands[0]).ravel(), jac=True,
                   method="L-BFGS-B", options={"maxiter": 5000})
    return res.x.reshape(-1, 3), {"face_match_embed": fm, "converged": bool(res.success),
                                  "n_breaking": len(d.breaking)}


CREST = os.environ.get("CREST_BIN", "crest")
CREST_LEVEL = os.environ.get("CREST_LEVEL", "--gfnff")
CREST_MODE = os.environ.get("CREST_MODE", "--quick")


def _read_multixyz(text):
    lines, out, k = text.splitlines(), [], 0
    while k < len(lines) and lines[k].strip():
        n = int(lines[k].split()[0])
        out.append(np.array([[float(v) for v in ln.split()[1:4]] for ln in lines[k + 2:k + 2 + n]]))
        k += n + 2
    return out


def m6(d: Drawing, seed=0xC0FFEE):
    """M5 with the conformer re-relaxation and ranking done at GFN2 (the ceiling showed GFN2 ranks
    the diastereomeric TSs far better than GFN1: 10/12 vs 7/12 signs)."""
    return m5(d, seed, polish_method="GFN2-xTB")


def oracle2(d: Drawing, x_ref):
    from lobile import tsclean

    mol0 = d.molecule()
    mol0.coords = x_ref.copy()
    o = tsclean.relax(mol0, _cal_restraints(d), method="GFN2-xTB", fmax=0.03, max_steps=300)
    return o.mol.coords, {"converged": bool(o.converged)}


def m5(d: Drawing, seed=0xC0FFEE, n_keep=8, threads=4, polish_method=METHOD):
    """M4, then a CREST conformer search (GFN-FF, half bonds constrained at their calibrated
    lengths), then the n_keep best CREST conformers re-relaxed under the GFN1 restraints; keep the
    lowest GFN1 energy. Each run in its own directory (never two xtb/crest runs in one cwd)."""
    import shutil
    import subprocess
    import tempfile

    from lobile import tsclean
    from lobile.elements import symbol_of

    x0, info = m4(d, seed)
    work = Path(tempfile.mkdtemp(prefix="crest-", dir=os.environ.get("CREST_SCRATCH", None)))
    try:
        (work / "start.xyz").write_text(f"{len(d.numbers)}\n\n" + "".join(
            f"{symbol_of(z)} {p[0]:.6f} {p[1]:.6f} {p[2]:.6f}\n" for z, p in zip(d.numbers, x0)))
        cons = "$constrain\n  force constant=1.0\n" + "".join(
            f"  distance: {i + 1}, {j + 1}, {t:.4f}\n" for (i, j), t in _targets_cal(d).items()) + "$end\n"
        (work / "constrain.inp").write_text(cons)
        cmd = [CREST, "start.xyz", "--cinp", "constrain.inp", CREST_LEVEL, CREST_MODE,
               "--chrg", str(d.charge), "--uhf", str(d.mult - 1), "-T", str(threads), "--noreftopo",
               "--legacy"]  # CREST 3.0.2 native parser crashes on $constrain blocks
        t0 = time.time()
        p = subprocess.run(cmd, cwd=work, capture_output=True, text=True, timeout=3600, check=False)
        info["crest_s"] = round(time.time() - t0, 1)
        f = work / "crest_conformers.xyz"
        if not f.exists():
            info["crest_error"] = (p.stdout[-300:] + p.stderr[-300:]).strip()
            return x0, info
        confs = _read_multixyz(f.read_text())
        info["crest_n"] = len(confs)
        best = None
        for x in [x0] + confs[:n_keep]:
            mol = d.molecule()
            mol.coords = x
            if face_match(d.face, d.numbers, d.bonds, x) < 1.0:
                continue
            res = tsclean.relax(mol, _cal_restraints(d), method=polish_method, fmax=0.03, max_steps=150)
            if best is None or res.energy_hartree < best.energy_hartree:
                best = res
        return best.mol.coords, info
    finally:
        shutil.rmtree(work, ignore_errors=True)


ENGINES = {"M6": m6, "M5": m5, "SEAM": seam, "M0": m0, "M1": m1, "M0c": m0c, "M2": m2, "M3": m3, "M2e": m2e, "M4": m4, "M4g": m4g}


# -- scoring ---------------------------------------------------------------------------


def score(x, x_ref, ref, d: Drawing):
    heavy = [k for k, z in enumerate(d.numbers) if z > 1]
    dd = lambda X, i, j: float(np.linalg.norm(X[i] - X[j]))  # noqa: E731
    pr = [dd(x_ref, i, j) for i, j in d.pairs]
    pm = [dd(x, i, j) for i, j in d.pairs]
    err = [round(a - b, 3) for a, b in zip(pm, pr)]
    core = ref.get("core") or heavy
    out = {"pairs": [list(p) for p in d.pairs], "d_ref": [round(v, 3) for v in pr],
           "d_out": [round(v, 3) for v in pm], "d_err": err,
           "max_abs_derr": round(max((abs(e) for e in err), default=float("nan")), 3),
           "core_rmsd": round(kabsch(x[core], x_ref[core]), 3),
           "heavy_rmsd": round(kabsch(x[heavy], x_ref[heavy]), 3),
           "face_ok": face_match(d.face, d.numbers, d.bonds, x) == 1.0,
           "n_face_labels": len(d.face)}
    out["pass"] = bool(d.pairs) and out["core_rmsd"] <= 0.25 and out["max_abs_derr"] <= 0.15
    return out


def run(label, ref, engine, base):
    from lobile.engines import tb

    out = {"ts": label, "engine": engine, "method": METHOD, "paper": ref.get("paper", ref.get("step")),
           "charge": int(ref.get("charge", 0)), "mult": int(ref.get("mult", 1))}
    try:
        rm = ref_molecule(ref, base)
        x_ref = rm.coords.copy()
        d = draw(rm, ref.get("pairs", []))
        del rm  # the engines never see the reference geometry (only "dft"/"oracle" use x_ref)
        t0 = time.time()
        if engine == "dft":
            x, info = x_ref, {}
        elif engine == "oracle2":
            x, info = oracle2(d, x_ref)
        elif engine == "oracle":
            # CEILING, not an engine: M0c's restrained relax started from the DFT TS itself. Says
            # whether the restrained surface has its minimum at the DFT TS, i.e. whether the
            # button's target is right independent of finding the basin.
            from lobile import tsclean

            mol0 = d.molecule()
            mol0.coords = x_ref.copy()
            o = tsclean.relax(mol0, _cal_restraints(d), method=METHOD, fmax=0.03, max_steps=300)
            x, info = o.mol.coords, {"converged": bool(o.converged)}
        else:
            x, info = ENGINES[engine](d)
        out["s"] = round(time.time() - t0, 2)
        mol = d.molecule()
        mol.coords = np.asarray(x)
        t1 = time.time()
        out["E_h"] = tb.singlepoint(mol, METHOD).energy
        out["sp_s"] = round(time.time() - t1, 3)
        out.update(info)
        out.update(score(np.asarray(x), x_ref, ref, d))
        out["xyz"] = "".join(f"{s} {p[0]:.5f} {p[1]:.5f} {p[2]:.5f}\n" for s, p in zip(mol.symbols, x))
    except Exception as e:  # noqa: BLE001
        out["error"] = f"{type(e).__name__}: {e}"[:300]
        out["trace"] = traceback.format_exc()[-1200:]
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("refs")
    ap.add_argument("engine", choices=[*ENGINES, "dft", "oracle", "oracle2"])
    ap.add_argument("out")
    ap.add_argument("-j", type=int, default=16)
    ap.add_argument("--only", default="")
    a = ap.parse_args()
    base = Path(a.refs).resolve().parent
    refs = json.load(open(a.refs))
    if a.only:
        refs = {k: v for k, v in refs.items() if k in a.only.split(",")}
    done = {r["ts"] for r in map(json.loads, open(a.out))} if os.path.exists(a.out) else set()
    with ProcessPoolExecutor(a.j) as ex, open(a.out, "a") as fo:
        futs = [ex.submit(run, k, v, a.engine, base) for k, v in refs.items() if k not in done]
        for fu in as_completed(futs):
            r = fu.result()
            fo.write(json.dumps(r) + "\n")
            fo.flush()
            print(r["ts"], a.engine, "PASS" if r.get("pass") else "fail", r.get("core_rmsd"),
                  r.get("max_abs_derr"), r.get("face_ok"), r.get("s"), r.get("error", "")[:100], flush=True)
