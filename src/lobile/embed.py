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


def _stereo_from_coords(rd: Chem.Mol, coords: np.ndarray) -> bool:
    """Tag E/Z and R/S on rd from the drawn coordinates. True if any stereo element was set."""
    conf = Chem.Conformer(rd.GetNumAtoms())
    for k, c in enumerate(coords):
        conf.SetAtomPosition(k, [float(x) for x in c])
    cid = rd.AddConformer(conf, assignId=True)
    try:
        Chem.AssignStereochemistryFrom3D(rd, confId=cid)
    except Exception:  # noqa: BLE001 - unsanitised graph: no stereo
        return False
    finally:
        rd.RemoveAllConformers()
    return any(a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED for a in rd.GetAtoms()) or any(
        b.GetStereo() != Chem.BondStereo.STEREONONE for b in rd.GetBonds())


def ts_conformers(mol: Molecule, targets: dict[tuple[int, int], float], *, n: int = 12,
                  seed: int = 0xC0FFEE, slack: float = 0.05, keep_stereo: bool = True) -> list[np.ndarray]:
    """Coordinates (A) of up to n conformers with partial pairs at their target distances.

    keep_stereo: E/Z and R/S of the non-partial graph are read off the drawn geometry and held.
    Torsions are free; configuration is the user's. Without this, an E hydrazone can come back Z
    and the search converges to a different, equally valid, saddle.
    """
    rd = _rdkit_graph(mol)
    stereo = keep_stereo and _stereo_from_coords(rd, mol.coords)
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
    ps.enforceChirality = stereo
    ps.useExpTorsionAnglePrefs = True
    ps.pruneRmsThresh = 0.3
    cids = list(AllChem.EmbedMultipleConfs(rd, numConfs=n, params=ps))
    out = []
    for cid in cids:
        out.append(np.array(rd.GetConformer(cid).GetPositions()))
    return out
