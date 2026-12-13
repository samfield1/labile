"""Partial-bond force field v0: a TS-shaped minimum in milliseconds, no quantum chemistry.

The drawn graph minus its half bonds is an ordinary molecule (or several), so MMFF94 types it.
The half bonds are added as stiff harmonic distance terms, plus approach-angle terms at their
ends:
  * Burgi-Dunitz: a nucleophile attacking an sp2 atom A (A has a drawn order >= 1.5 to some
    neighbour N) holds Nu...A=N near ANGLE_BD;
  * collinear: an atom with two half bonds (SN2 carbon, transferring H) holds them at 180 deg.
UFF is the fallback when MMFF cannot type the graph (radicals, odd valences).

Targets come from `ts_length`: drawn half bond -> ratio x (rcov_i + rcov_j), the ratio fitted on
published DFT transition states (benchmarks/ts20/calib.json, training papers only). This is a
proxy for the real thing, the saddle of a QM surface; it reproduces the median TS, not a specific
early or late one (the spread for forming C-C is ~0.2 A on the training data).
"""
from __future__ import annotations

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, rdForceFieldHelpers
from rdkit.ForceField import rdForceField  # noqa: F401 - registers the FF classes

from lobile.bonds import PARTIAL_HI
from lobile.elements import covalent_radius
from lobile.molecule import Molecule

#: Burgi-Dunitz / Houk approach angle (deg) for attack at an sp2 centre.
ANGLE_BD = 107.0
#: Stiffness of half-bond distance terms (kcal/mol/A^2) and of approach angles (kcal/mol/rad^2).
K_DIST = 3000.0
K_ANGLE = 60.0

#: Drawn half bond -> TS length ratio to the single-bond sum, by element pair. A CONVENTION, fitted
#: by benchmarks/ts20/calibrate.py (median over the training papers: 28 older refs + 6 ts20
#: papers; n in calib.json). Forming C-C (n=34) has sd 0.15 in ratio, i.e. ~0.2 A.
TS_RATIO = {"C-C": 1.4807, "C-N": 1.2929, "N-N": 1.1996, "H-N": 1.2504, "Br-C": 1.3779,
            "C-I": 1.256, "C-H": 1.2938, "B-H": 1.3041}
TS_RATIO_DEFAULT = 1.2822  # pooled non-C-C median


def _calib() -> dict:
    return {"ratio": TS_RATIO, "default_ratio": TS_RATIO_DEFAULT}


def ts_length(z1: int, z2: int, calib: dict | None = None) -> float:
    """Length (A) of a drawn half bond in a typical TS, from the fitted ratio table."""
    from lobile.elements import symbol_of as symbol

    c = calib or _calib()
    key = "-".join(sorted((symbol(int(z1)), symbol(int(z2)))))
    r = c["ratio"].get(key, c["default_ratio"])
    return r * (covalent_radius(int(z1)) + covalent_radius(int(z2)))


def _graph(mol: Molecule) -> Chem.Mol:
    from lobile.embed import _rdkit_graph

    rd = _rdkit_graph(mol, kekule=True)
    rd.UpdatePropertyCache(strict=False)
    return rd


def minimize(mol: Molecule, coords: np.ndarray, targets: dict[tuple[int, int], float] | None = None,
             *, max_iters: int = 2000) -> tuple[np.ndarray, dict]:
    """Relax coords on MMFF94 (UFF fallback) + half-bond terms. Returns (coords, info)."""
    partial = [(i, j) for (i, j), o in mol.bonds.items() if 0 < o < PARTIAL_HI]
    if targets is None:
        targets = {p: ts_length(mol.numbers[p[0]], mol.numbers[p[1]]) for p in partial}
    rd = _graph(mol)
    conf = Chem.Conformer(rd.GetNumAtoms())
    for k, c in enumerate(coords):
        conf.SetAtomPosition(k, [float(v) for v in c])
    rd.RemoveAllConformers()
    rd.AddConformer(conf, assignId=True)
    kind = "MMFF94"
    ff = None
    try:
        props = rdForceFieldHelpers.MMFFGetMoleculeProperties(rd)
        if props is not None:
            ff = rdForceFieldHelpers.MMFFGetMoleculeForceField(rd, props, ignoreInterfragInteractions=False)
    except Exception:  # noqa: BLE001
        ff = None
    if ff is None:
        kind = "UFF"
        ff = AllChem.UFFGetMoleculeForceField(rd, ignoreInterfragInteractions=False)
    add_d = ff.MMFFAddDistanceConstraint if kind == "MMFF94" else ff.UFFAddDistanceConstraint
    add_a = ff.MMFFAddAngleConstraint if kind == "MMFF94" else ff.UFFAddAngleConstraint
    for (i, j), t in targets.items():
        add_d(int(i), int(j), False, float(t), float(t), K_DIST)
    # approach angles
    hp = {}
    for i, j in targets:
        hp.setdefault(i, []).append(j)
        hp.setdefault(j, []).append(i)
    n_ang = 0
    for a, partners in hp.items():
        if len(partners) >= 2:  # SN2 carbon or transferring H: collinear
            p, q = partners[:2]
            add_a(int(p), int(a), int(q), False, 180.0, 180.0, K_ANGLE)
            n_ang += 1
            continue
        nu = partners[0]
        pi = [nb for (x, y), o in mol.bonds.items() if o >= 1.25 and a in (x, y)
              for nb in (x, y) if nb != a]
        for nb in pi[:1]:
            add_a(int(nu), int(a), int(nb), False, ANGLE_BD, ANGLE_BD, K_ANGLE)
            n_ang += 1
    ff.Initialize()
    conv = ff.Minimize(maxIts=max_iters)
    x = np.array(ff.Positions()).reshape(-1, 3)
    return x, {"ff": kind, "ff_converged": conv == 0, "n_angle_terms": n_ang,
               "ff_energy": float(ff.CalcEnergy())}


# -- the button ------------------------------------------------------------------------


def face_labels(numbers, bonds, x) -> dict[int, int]:
    """Parity (+1/-1) at each centre with >= 4 drawn neighbours, at least one of them through a
    half bond, and pairwise-distinct neighbour environments (Weisfeiler-Lehman colours). It is the
    face the user drew (endo/exo, which side is attacked) as labels; see benchmarks/ts20/textbook.py."""
    n = len(numbers)
    nb = [[] for _ in range(n)]
    for (i, j), o in bonds.items():
        nb[i].append((j, o))
        nb[j].append((i, o))
    col = [str(int(z)) for z in numbers]
    for _ in range(8):
        col = [col[i] + "|" + ",".join(sorted(f"{col[j]}:{o:g}" for j, o in nb[i])) for i in range(n)]
        uniq = {c: k for k, c in enumerate(sorted(set(col)))}
        col = [str(uniq[c]) for c in col]
    out = {}
    for c in range(n):
        nbs = sorted(j for j, _ in nb[c])
        if len(nbs) < 4 or not any(o < 0.75 for _, o in nb[c]) or len({col[j] for j in nbs}) < len(nbs):
            continue
        a, b, c3, d = (x[k] for k in nbs[:4])
        m = np.array([a - d, b - d, c3 - d])
        v = np.linalg.det(m) / max(1e-9, np.prod(np.linalg.norm(m, axis=1)))
        if abs(v) > 0.1:
            out[c] = int(np.sign(v))
    return out


# Atoms whose contacts are ionic or dative and so legitimately rearrange: not checked by the guard.
_GUARD_SKIP_Z = {3, 4, 5, 11, 12, 13, 19, 20, 29, 30, 46}


def topology_changed(numbers, bonds, x, new_f: float = 1.15, broken_f: float = 1.5) -> list:
    """Spectator-topology guard. Returns the pairs (i, j, '+'/'-') where `x` forms a bond the drawing
    does not have (d < new_f * rcov sum) or breaks a drawn full bond (order >= 1, d > broken_f * rcov
    sum). Partial bonds and contacts to metals and boron are ignored. A restrained minimisation
    can otherwise slide into different chemistry, e.g. a silyl hop or a new C-O bond (ts20
    benchmark, palhinine 33a and pseudolaric), and its lower energy then wins the ranking."""
    from rdkit import Chem

    pt = Chem.GetPeriodicTable()
    z = np.asarray(numbers)
    n = len(z)
    rc = np.array([pt.GetRcovalent(int(a)) for a in z])
    rs = rc[:, None] + rc[None]
    d = np.linalg.norm(np.asarray(x)[:, None] - np.asarray(x)[None], axis=-1)
    drawn = np.zeros((n, n), bool)
    full = np.zeros((n, n), bool)
    for (i, j), o in bonds.items():
        drawn[i, j] = drawn[j, i] = True
        if o >= 1:
            full[i, j] = full[j, i] = True
    skip = np.isin(z, list(_GUARD_SKIP_Z))
    ok = ~(skip[:, None] | skip[None])
    new = np.triu((d < new_f * rs) & ~drawn & ok, 1)
    brk = np.triu(full & (d > broken_f * rs) & ok, 1)
    return ([(int(i), int(j), "+") for i, j in zip(*np.where(new))]
            + [(int(i), int(j), "-") for i, j in zip(*np.where(brk))])


def ts_minimize(mol: Molecule, *, method: str = "GFN1-xTB", solvent: str | None = None,
                n_conformers: int = 30, polish: int = 3, k_restraint: float = 30.0,
                seed: int = 0xC0FFEE, callback=None) -> dict:
    """Drawing in, lobile TS structure out (a restrained minimum, not a saddle).

    1. targets: every half bond at its calibrated TS length (`ts_length`);
    2. n_conformers bounds-embedded starts, half on the product-like graph (forming ring closed),
       configuration and face taken from the drawn coordinates as labels;
    3. partial-bond FF on each, ranked by a GFN1 single point (the 'instant energy');
    4. the best `polish` get <= 80 GFN1 steps under the half-bond restraints (polish=0: FF only).
    Returns the lowest by GFN1 energy, with that energy, timings and how many starts kept the face.
    """
    import time

    from lobile import tsclean
    from lobile.embed import ts_conformers
    from lobile.engines import tb

    t0 = time.time()
    partial = [(i, j) for (i, j), o in mol.bonds.items() if 0 < o < PARTIAL_HI]
    if not partial:
        raise ValueError("no half bonds: draw the forming/breaking bonds as partial first")
    targets = {p: ts_length(mol.numbers[p[0]], mol.numbers[p[1]]) for p in partial}
    face = face_labels(mol.numbers, mol.bonds, mol.coords)
    confs = ts_conformers(mol, targets, n=n_conformers, seed=seed, graph="both")
    calc = tb.calculator_for(mol, method, solvent)
    ranked = []
    for c in confs:
        x, _ = minimize(mol, c, targets)
        got = face_labels(mol.numbers, mol.bonds, x)
        if any(got.get(a) != s for a, s in face.items()):
            continue
        if topology_changed(mol.numbers, mol.bonds, x):
            continue
        try:
            ranked.append((calc.compute(x).energy, x))
        except Exception:  # noqa: BLE001, S112
            continue
    if not ranked:
        raise RuntimeError(f"none of {len(confs)} embedded starts kept the drawn face and topology")
    ranked.sort(key=lambda t: t[0])
    t_ff = time.time() - t0
    best_e, best_x = ranked[0]
    if polish:
        rs = [tsclean.Restraint("distance", p, t, k_restraint, "partial-bond") for p, t in targets.items()]
        polished = []
        for _, x in ranked[:polish]:
            trial = mol.copy()
            trial.coords = x
            res = tsclean.relax(trial, rs, method=method, solvent=solvent, fmax=0.05, max_steps=80,
                                callback=callback)
            polished.append((res.energy_hartree, res.mol.coords))
        clean = [p for p in polished if not topology_changed(mol.numbers, mol.bonds, p[1])]
        best_e, best_x = min(clean or polished, key=lambda t: t[0])
    changed = topology_changed(mol.numbers, mol.bonds, best_x)
    out = mol.copy()
    out.coords = np.asarray(best_x)
    return {"molecule": out, "energy_hartree": float(best_e), "method": calc.compute(best_x).method,
            "seconds": round(time.time() - t0, 2), "seconds_ff": round(t_ff, 2),
            "n_starts": len(confs), "n_face_ok": len(ranked), "polished": polish,
            "targets": {f"{i}-{j}": round(t, 3) for (i, j), t in targets.items()},
            "topology_changed": changed,
            "note": "restrained minimum (not a saddle); energy = GFN1 single point, gas phase"
                    + ("; WARNING spectator bonds changed: " + str(changed) if changed else "")}
