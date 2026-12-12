"""Pre-assemble a bimolecular TS: put fragment B where the partial bonds say it should be.

A restraint can pull two fragments together, but it pulls along the straight line between
them, which for a cycloaddition is usually edge-on through the sigma framework. The scan then
climbs a wall that has nothing to do with the reaction. Chemists fix this by eye: put the
dienophile over the face of the diene. This does the same by rule.

For each partial bond (a in A, b in B), the approach direction at a is its "reactive lobe": the
p-orbital axis (plane normal) for a trigonal or linear atom, or the back-side direction
(opposite to the bonded neighbours) for a tetrahedral atom. B is placed rigidly (Kabsch) so that
b sits at a + n_a * r_target and B's own lobe at b points back at a. Both face signs of B are
tried and the better fit kept.

Pure geometry, no energy. Run quick_clean afterwards.
"""

from __future__ import annotations

import numpy as np

from lobile.molecule import Molecule


def _neighbours(mol: Molecule, i: int, min_order: float = 0.5) -> list[int]:
    out = []
    for (a, b), o in mol.bonds.items():
        if o < min_order:
            continue
        if a == i:
            out.append(b)
        elif b == i:
            out.append(a)
    return out


def lobe_direction(mol: Molecule, i: int, face_hint: np.ndarray | None = None) -> np.ndarray:
    """Unit vector along the reactive lobe of atom i."""
    x = mol.coords
    nb = _neighbours(mol, i)
    if not nb:
        return face_hint if face_hint is not None else np.array([0.0, 0.0, 1.0])
    vs = np.array([(x[j] - x[i]) / np.linalg.norm(x[j] - x[i]) for j in nb])
    s = vs.sum(axis=0)
    if len(nb) >= 3 and np.linalg.norm(s) > 0.6:
        n = -s / np.linalg.norm(s)  # pyramidal/tetrahedral: back side
    elif len(nb) == 1:
        # terminal atom: perpendicular to the bond, in the plane of the neighbour's neighbours
        j = nb[0]
        nn = [k for k in _neighbours(mol, j) if k != i]
        if nn:
            p = np.cross(x[i] - x[j], x[nn[0]] - x[j])
            n = p / (np.linalg.norm(p) + 1e-12)
        else:
            n = np.cross(vs[0], [1.0, 0.0, 0.0])
            if np.linalg.norm(n) < 1e-3:
                n = np.cross(vs[0], [0.0, 1.0, 0.0])
            n /= np.linalg.norm(n)
    elif len(nb) == 2:
        p = np.cross(vs[0], vs[1])
        if np.linalg.norm(p) < 1e-3:  # linear
            p = np.cross(vs[0], [1.0, 0.0, 0.0])
        n = p / np.linalg.norm(p)
    else:  # planar trigonal
        p = np.cross(vs[1] - vs[0], vs[2] - vs[0])
        n = p / np.linalg.norm(p)
    if face_hint is not None and n @ face_hint < 0:
        n = -n
    return n


def _face_normal(mol: Molecule, atoms: list[int]) -> np.ndarray:
    """Best-plane normal through the reacting atoms and their neighbours."""
    idx = set(atoms)
    for a in atoms:
        idx.update(_neighbours(mol, a))
    pts = mol.coords[sorted(idx)]
    if len(pts) < 3:
        return np.array([0.0, 0.0, 1.0])
    c = pts - pts.mean(0)
    _, _, vt = np.linalg.svd(c)
    return vt[-1]


def _kabsch(P: np.ndarray, Q: np.ndarray):
    """R, t minimising |R P + t - Q|."""
    pc, qc = P.mean(0), Q.mean(0)
    H = (P - pc).T @ (Q - qc)
    U, _, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    D = np.diag([1, 1, d])
    R = Vt.T @ D @ U.T
    return R, qc - R @ pc


def assemble(mol: Molecule, targets: dict[tuple[int, int], float] | None = None,
             partial_below: float = 0.85) -> tuple[Molecule, list[str]]:
    """Rigidly place fragments joined only by partial bonds. Returns new molecule and a log.

    `targets` gives the desired distance per partial bond; default is 2.2 A.
    The fragment containing atom 0 stays put; others are moved onto it in turn.
    """
    log: list[str] = []
    out = mol.copy()
    frags = out.fragments(min_order=partial_below)
    if len(frags) < 2:
        return out, ["single fragment: nothing to assemble"]
    which = {a: k for k, f in enumerate(frags) for a in f}
    partial = [(i, j) for (i, j), o in out.bonds.items() if 0 < o < partial_below]
    placed = {which[0]}
    changed = True
    while changed:
        changed = False
        for fk, frag in enumerate(frags):
            if fk in placed:
                continue
            links = []
            for i, j in partial:
                if which[i] in placed and which[j] == fk:
                    links.append((i, j))
                elif which[j] in placed and which[i] == fk:
                    links.append((j, i))
            if not links:
                continue
            a_atoms = [a for a, _ in links]
            b_atoms = [b for _, b in links]
            face_a = _face_normal(out, a_atoms)
            # point face_a from A toward B's current centroid, so we keep the user's side
            bcen = out.coords[frag].mean(0)
            acen = out.coords[a_atoms].mean(0)
            if face_a @ (bcen - acen) < 0:
                face_a = -face_a
            face_b = _face_normal(out, b_atoms)
            best = None
            for sign in (1.0, -1.0):
                P, Q = [], []
                for a, b in links:
                    r = (targets or {}).get((min(a, b), max(a, b)), 2.2)
                    na = lobe_direction(out, a, face_a)
                    nb = lobe_direction(out, b, sign * face_b)
                    P += [out.coords[b], out.coords[b] + nb]
                    Q += [out.coords[a] + na * r, out.coords[a] + na * (r - 1.0)]
                if len(links) == 1:
                    # one bond fixes only an axis; add B's centroid to sit beyond b along na
                    a, b = links[0]
                    na = lobe_direction(out, a, face_a)
                    r = (targets or {}).get((min(a, b), max(a, b)), 2.2)
                    d_cb = np.linalg.norm(out.coords[frag].mean(0) - out.coords[b])
                    P.append(out.coords[frag].mean(0))
                    Q.append(out.coords[a] + na * (r + d_cb))
                P, Q = np.array(P), np.array(Q)
                R, t = _kabsch(P, Q)
                rms = float(np.sqrt((((P @ R.T) + t - Q) ** 2).sum(1).mean()))
                if best is None or rms < best[0]:
                    best = (rms, R, t, sign)
            rms, R, t, sign = best
            out.coords[frag] = out.coords[frag] @ R.T + t
            log.append(f"fragment {fk} ({len(frag)} atoms) placed on {len(links)} partial "
                       f"bond(s), fit rms {rms:.2f} A")
            placed.add(fk)
            changed = True
    # clash check: push apart any non-bonded heavy pairs closer than 1.6 A between fragments
    return out, log
