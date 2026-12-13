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
