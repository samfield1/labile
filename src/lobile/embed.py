"""TS-shaped conformers by distance-bounds embedding.

A restrained relaxation is local: if the diene starts s-trans, no amount of pulling on the
termini makes it s-cis. Distance geometry is not local. Put the partial-bond target distances
into RDKit's bounds matrix and ETKDG generates conformers that already satisfy them, with every
other torsion sampled. Then score with GFN2 plus the restraints and keep the best.

Prior art: autodE (Young, Silcock, Duarte, Angew. Chem. 2021) builds TS guesses the same way.
Here the targets come from the user's float bond orders through the fitted Pauling map.
"""

from __future__ import annotations

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, rdDistGeom
from rdkit.DistanceGeometry import DoTriangleSmoothing

from lobile.bonds import PARTIAL_HI
from lobile.molecule import Molecule


def _rdkit_graph(mol: Molecule) -> Chem.Mol:
    """RDKit mol over the non-partial bonds, with orders rounded for ETKDG's hybridisation only."""
    rw = Chem.RWMol()
    for z in mol.numbers:
        a = Chem.Atom(int(z))
        a.SetNoImplicit(True)
        rw.AddAtom(a)
    for (i, j), o in mol.bonds.items():
        if o < PARTIAL_HI:
            continue
        if 1.25 <= o < 1.75:
            bt = Chem.BondType.AROMATIC
        elif o >= 2.5:
            bt = Chem.BondType.TRIPLE
        elif o >= 1.75:
            bt = Chem.BondType.DOUBLE
        else:
            bt = Chem.BondType.SINGLE
        rw.AddBond(int(i), int(j), bt)
    m = rw.GetMol()
    try:
        # formal charges so that sanitisation accepts 4-valent N etc.
        for a in m.GetAtoms():
            val = sum(b.GetBondTypeAsDouble() for b in a.GetBonds())
            if a.GetAtomicNum() == 7 and val >= 3.99:
                a.SetFormalCharge(1)
            if a.GetAtomicNum() == 8 and a.GetDegree() == 1 and val < 1.5:
                a.SetFormalCharge(-1)
        Chem.SanitizeMol(m, Chem.SanitizeFlags.SANITIZE_ALL ^ Chem.SanitizeFlags.SANITIZE_PROPERTIES)
    except Exception:  # noqa: BLE001
        m.UpdatePropertyCache(strict=False)
        Chem.FastFindRings(m)
    return m


def ts_conformers(mol: Molecule, targets: dict[tuple[int, int], float], *, n: int = 12,
                  seed: int = 0xC0FFEE, slack: float = 0.05) -> list[np.ndarray]:
    """Coordinates (A) of up to n conformers with partial pairs at their target distances."""
    rd = _rdkit_graph(mol)
    bm = rdDistGeom.GetMoleculeBoundsMatrix(rd)
    for (i, j), t in targets.items():
        a, b = (i, j) if i < j else (j, i)
        bm[a][b] = t + slack  # upper triangle = upper bound
        bm[b][a] = max(0.5, t - slack)  # lower triangle = lower bound
    # 1,3 neighbours across a partial bond: keep them out of each other's way
    DoTriangleSmoothing(bm)
    ps = AllChem.ETKDGv3()
    ps.randomSeed = seed
    ps.useRandomCoords = True
    ps.SetBoundsMat(bm)
    ps.enforceChirality = False
    ps.useExpTorsionAnglePrefs = True
    ps.pruneRmsThresh = 0.3
    cids = list(AllChem.EmbedMultipleConfs(rd, numConfs=n, params=ps))
    out = []
    for cid in cids:
        out.append(np.array(rd.GetConformer(cid).GetPositions()))
    return out
