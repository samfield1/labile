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


def _rdkit_graph(mol: Molecule, kekule: bool = False) -> Chem.Mol:
    """RDKit mol over the non-partial bonds, with orders rounded for ETKDG's hybridisation only.

    A drawn 1.5 is aromatic only on a ring bond (benzene drawn as 1.5s). Off a ring, e.g. the
    central bond of a Diels-Alder diene in the TS, RDKit refuses aromatic flags, so 1.5 bonds
    become a greedy Kekule pattern (double where neither atom already has one): same sp2
    geometry for the embedder. kekule=True does that for every 1.5 bond.
    """
    kept = [((i, j), o) for (i, j), o in mol.bonds.items() if o >= PARTIAL_HI]
    ring = Chem.RWMol()
    for z in mol.numbers:
        ring.AddAtom(Chem.Atom(int(z)))
    for (i, j), _ in kept:
        ring.AddBond(int(i), int(j), Chem.BondType.SINGLE)
    rm = ring.GetMol()
    Chem.FastFindRings(rm)
    in_ring = {(min(b.GetBeginAtomIdx(), b.GetEndAtomIdx()), max(b.GetBeginAtomIdx(), b.GetEndAtomIdx()))
               for b in rm.GetBonds() if b.IsInRing()}
    has_double = set()
    for (i, j), o in kept:
        if o >= 1.75:
            has_double.update((i, j))
    rw = Chem.RWMol()
    for z in mol.numbers:
        a = Chem.Atom(int(z))
        a.SetNoImplicit(True)
        rw.AddAtom(a)
    for (i, j), o in sorted(kept):
        if 1.25 <= o < 1.75:
            if not kekule and (min(i, j), max(i, j)) in in_ring:
                bt = Chem.BondType.AROMATIC
            elif i not in has_double and j not in has_double:
                bt = Chem.BondType.DOUBLE
                has_double.update((i, j))
            else:
                bt = Chem.BondType.SINGLE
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


def _product_graph(mol: Molecule, targets) -> Chem.Mol:
    """The ring the TS is closing, as ETKDG understands rings: half bonds become single bonds and
    any multiple bond at a half-bond atom becomes single (those centres are on their way to sp3).
    Pair distances are then set to their targets in the bounds matrix, so this graph only shapes
    the 1-3 and 1-4 geometry around the forming bonds."""
    pb = {(min(i, j), max(i, j)) for i, j in targets}
    touch = {a for p in pb for a in p}
    rw = Chem.RWMol()
    for z in mol.numbers:
        a = Chem.Atom(int(z))
        a.SetNoImplicit(True)
        rw.AddAtom(a)
    for (i, j), o in sorted(mol.bonds.items()):
        key = (min(i, j), max(i, j))
        if key in pb or o >= PARTIAL_HI and (i in touch or j in touch):
            bt = Chem.BondType.SINGLE
        elif o < PARTIAL_HI:
            continue
        elif o >= 2.5:
            bt = Chem.BondType.TRIPLE
        elif o >= 1.75:
            bt = Chem.BondType.DOUBLE
        else:
            bt = Chem.BondType.SINGLE
        rw.AddBond(int(i), int(j), bt)
    rd = rw.GetMol()
    rd.UpdatePropertyCache(strict=False)
    Chem.FastFindRings(rd)
    return rd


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


def stereo_tags(mol: Molecule, coords: np.ndarray | None = None) -> dict:
    """Configuration of the non-partial graph as labels (RDKit chiral tags and bond stereo), read
    off coords (default mol.coords). This is the information in a wedge-and-hash drawing and
    nothing more: no distances, no conformation. `ts_conformers(stereo=...)` takes it back."""
    out = {"atoms": {}, "bonds": [], "kekule": False}
    try:
        rd = _rdkit_graph(mol)
        Chem.MolToSmiles(rd)  # the aromatic graph must be usable, as in ts_conformers
    except Exception:  # noqa: BLE001
        rd = _rdkit_graph(mol, kekule=True)
        out["kekule"] = True
    if not _stereo_from_coords(rd, mol.coords if coords is None else coords):
        return out
    for a in rd.GetAtoms():
        if a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED:
            out["atoms"][a.GetIdx()] = int(a.GetChiralTag())
    for b in rd.GetBonds():
        if b.GetStereo() != Chem.BondStereo.STEREONONE and len(b.GetStereoAtoms()) == 2:
            out["bonds"].append([b.GetBeginAtomIdx(), b.GetEndAtomIdx(), int(b.GetStereo()),
                                 list(b.GetStereoAtoms())])
    return out


def _apply_tags(rd: Chem.Mol, tags: dict) -> bool:
    for i, t in tags.get("atoms", {}).items():
        rd.GetAtomWithIdx(int(i)).SetChiralTag(Chem.ChiralType(t))
    for i, j, st, sa in tags.get("bonds", []):
        b = rd.GetBondBetweenAtoms(int(i), int(j))
        if b is None:
            continue
        b.SetStereoAtoms(int(sa[0]), int(sa[1]))
        b.SetStereo(Chem.BondStereo(st))
    return bool(tags.get("atoms") or tags.get("bonds"))


def ts_conformers(mol: Molecule, targets: dict[tuple[int, int], float], *, n: int = 12,
                  seed: int = 0xC0FFEE, slack: float = 0.05, keep_stereo: bool = True,
                  stereo: dict | None = None, graph: str = "drawn") -> list[np.ndarray]:
    """Coordinates (A) of up to n conformers with partial pairs at their target distances.

    keep_stereo: E/Z and R/S of the non-partial graph are read off the drawn geometry and held.
    Torsions are free; configuration is the user's. Without this, an E hydrazone can come back Z
    and the search converges to a different, equally valid, saddle.
    stereo: labels from `stereo_tags` instead of the coordinates (a drawing with no geometry).
    graph: "drawn" (half bonds absent from the ETKDG graph), "product" (`_product_graph`: the
    forming ring exists, so a Diels-Alder diene comes out s-cis and stacked), or "both" (half each).
    """
    if graph == "both":
        a = ts_conformers(mol, targets, n=(n + 1) // 2, seed=seed, slack=slack,
                          keep_stereo=keep_stereo, stereo=stereo, graph="product")
        b = ts_conformers(mol, targets, n=n // 2, seed=seed, slack=slack, keep_stereo=keep_stereo,
                          stereo=stereo, graph="drawn")
        return a + b
    if graph == "product":
        touch = {k for p in targets for k in p}
        tags = None
        if stereo is not None:
            tags = {"atoms": {i: t for i, t in stereo.get("atoms", {}).items() if int(i) not in touch},
                    "bonds": [b for b in stereo.get("bonds", []) if not {b[0], b[1]} & touch]}
        elif keep_stereo:
            tags = stereo_tags(mol)
            tags["atoms"] = {i: t for i, t in tags["atoms"].items() if int(i) not in touch}
            tags["bonds"] = [b for b in tags["bonds"] if not {b[0], b[1]} & touch]
        try:
            return _embed(mol, targets, _product_graph(mol, targets), n, seed, slack, False,
                          tags=tags or {"atoms": {}, "bonds": []}, approach=False)
        except Exception:  # noqa: BLE001 - fall back to the drawn graph
            return []
    if stereo is not None:
        # bonds are added in sorted order either way, so atom tags carry over to the Kekule graph
        try:
            rd = _rdkit_graph(mol, kekule=bool(stereo.get("kekule")))
            return _embed(mol, targets, rd, n, seed, slack, False, tags=stereo)
        except Exception:  # noqa: BLE001
            return _embed(mol, targets, _rdkit_graph(mol, kekule=True), n, seed, slack, False,
                          tags=stereo)
    try:
        return _embed(mol, targets, _rdkit_graph(mol), n, seed, slack, keep_stereo)
    except Exception:  # noqa: BLE001 - RDKit rejects some aromatic patterns (e.g. odd 1.5 rings)
        return _embed(mol, targets, _rdkit_graph(mol, kekule=True), n, seed, slack, keep_stereo)


#: Attack angle window (deg) at a half-bond end, k-i...j for each heavy neighbour k of i. Burgi-
#: Dunitz / Houk pericyclic TSs sit at ~100-110; an SN2 centre (two half bonds) holds its
#: substituents near 90 to both partners.
APPROACH = (95.0, 115.0)
APPROACH_SN2 = (80.0, 100.0)


def _approach_bounds(rd, bm, targets):
    """Without these, ETKDG puts a dienophile anywhere on a 2.2 A sphere around each terminus: the
    diene comes out twisted and a local minimiser never finds the ring-like TS basin (11 kcal/mol
    lower at GFN1 for butadiene + ethylene). Law of cosines on the 1-2 bound and the target."""
    count = {}
    for i, j in targets:
        count[i] = count.get(i, 0) + 1
        count[j] = count.get(j, 0) + 1
    for (i, j), t in targets.items():
        for a, b in ((i, j), (j, i)):
            lo_ang, hi_ang = APPROACH_SN2 if count[a] >= 2 else APPROACH
            for nb in rd.GetAtomWithIdx(int(a)).GetNeighbors():
                k = nb.GetIdx()
                if nb.GetAtomicNum() == 1 or k == b or (min(k, b), max(k, b)) in targets:
                    continue
                r = 0.5 * (bm[min(a, k)][max(a, k)] + bm[max(a, k)][min(a, k)])
                lo = np.sqrt(r * r + t * t - 2 * r * t * np.cos(np.radians(lo_ang)))
                hi = np.sqrt(r * r + t * t - 2 * r * t * np.cos(np.radians(hi_ang)))
                p, q = min(k, b), max(k, b)
                bm[p][q] = hi  # upper
                bm[q][p] = lo  # lower


def _embed(mol, targets, rd, n, seed, slack, keep_stereo, tags=None, approach=True):
    stereo = _apply_tags(rd, tags) if tags is not None else (
        keep_stereo and _stereo_from_coords(rd, mol.coords))
    base = rdDistGeom.GetMoleculeBoundsMatrix(rd)
    # Atoms that only meet through partial bonds (other fragment, or the far side of a forming
    # ring) carry van der Waals lower bounds, ~3 A for C...C. Triangle smoothing pushes those
    # against the ~2.2 A partial-bond targets and RDKit stops with "bad bounds". Relax those lower
    # bounds, more each round, until the matrix is consistent.
    frag = {k: f for f, atoms in enumerate(Chem.GetMolFrags(rd)) for k in atoms}
    near = {a for pair in targets for a in pair}
    near |= {nb.GetIdx() for a in list(near) for nb in rd.GetAtomWithIdx(int(a)).GetNeighbors()}
    n_at = rd.GetNumAtoms()
    bm = None
    for scale, approach_on in [(sc, ap) for ap in ((True, False) if approach else (False,))
                               for sc in (1.0, 0.85, 0.7, 0.55, 0.4)]:
        bm = base.copy()
        for i in range(n_at):
            for j in range(i + 1, n_at):
                if frag[i] != frag[j] or (i in near and j in near):
                    bm[j][i] = min(bm[j][i], max(1.0, bm[j][i] * scale))
        for (i, j), t in targets.items():
            a, b = (i, j) if i < j else (j, i)
            bm[a][b] = t + slack  # upper triangle = upper bound
            bm[b][a] = max(0.5, t - slack)  # lower triangle = lower bound
        if approach_on:
            _approach_bounds(rd, bm, targets)
        if DoTriangleSmoothing(bm):
            break
    ps = AllChem.ETKDGv3()
    ps.randomSeed = seed
    ps.useRandomCoords = True
    ps.SetBoundsMat(bm)
    ps.enforceChirality = stereo
    ps.useExpTorsionAnglePrefs = True
    ps.pruneRmsThresh = 0.3
    # RDKit embeds disconnected fragments one at a time by default, which throws away every
    # inter-fragment bound, i.e. exactly the partial bonds of a bimolecular TS.
    ps.embedFragmentsSeparately = False
    cids = list(AllChem.EmbedMultipleConfs(rd, numConfs=n, params=ps))
    out = []
    for cid in cids:
        out.append(np.array(rd.GetConformer(cid).GetPositions()))
    return out
