"""Live orbital service: GFN2 in-process, tracked orbitals, isosurface meshes.

One `Session` per browser tab. It remembers the previous frame's orbitals so that "HOMO" on the
screen is the same orbital frame to frame (commitment 2): identity by maximum overlap, sign by
phase alignment. Overlap here is the coefficient-space proxy (identity AO metric, see
`orbitals.overlap_matrix`): exact for zero displacement, good for small drags, degrades for big
jumps. A jump larger than `RETRACK_ANGSTROM` resets tracking to the index and says so.
"""

from __future__ import annotations

import time
from dataclasses import dataclass, field

import numpy as np
from skimage.measure import marching_cubes

from lobile import basis
from lobile.elements import BOHR_TO_ANGSTROM, HARTREE_TO_EV
from lobile.engines import tb
from lobile.molecule import Molecule

RETRACK_ANGSTROM = 1.5


@dataclass
class Tracked:
    label: str  # what the user asked for: "HOMO", "LUMO+1", or "#12"
    index: int  # where it is now
    coeffs: np.ndarray  # phase-aligned coefficients now
    overlap: float = 1.0


@dataclass
class Session:
    numbers: tuple | None = None
    charge: int = 0
    mult: int = 1
    method: str = "GFN2-xTB"
    coords: np.ndarray | None = None
    result: tb.TBResult | None = None
    tracked: dict[str, Tracked] = field(default_factory=dict)
    history: list[dict] = field(default_factory=list)
    overlap_kind: str = "exact"
    ibo: dict | None = None  # {"coords": ..., "C": ..., "q": ...}

    def compute(self, mol: Molecule, method="GFN2-xTB", solvent=None) -> tb.TBResult:
        same = (
            self.numbers == tuple(mol.numbers.tolist())
            and self.charge == mol.charge
            and self.mult == mol.mult
            and self.method == method
        )
        jumped = (
            not same
            or self.coords is None
            or np.abs(self.coords - mol.coords).max() > RETRACK_ANGSTROM
        )
        r = tb.singlepoint(mol, method, solvent)
        if jumped:
            self.tracked.clear()
        else:
            self._retrack(r, mol.coords)
        self.numbers = tuple(mol.numbers.tolist())
        self.charge, self.mult, self.method = mol.charge, mol.mult, method
        self.coords = mol.coords.copy()
        self.result = r
        return r

    def _retrack(self, r: tb.TBResult, new_coords: np.ndarray | None = None) -> None:
        C = r.coefficients
        # Exact: <psi_old(R_old)|psi_new(R_new)> with the cross-geometry AO overlap (PySCF over
        # the GFN2 basis). Falls back to the normalised coefficient cosine if integrals fail.
        try:
            from lobile.integrals import cross_overlap

            X = cross_overlap(np.array(self.numbers), self.coords, new_coords)
            proj = lambda c: np.abs(c @ X @ C)  # noqa: E731
            self.overlap_kind = "exact"
        except Exception:  # noqa: BLE001
            Cn = C / np.linalg.norm(C, axis=0)
            proj = lambda c: np.abs((c / np.linalg.norm(c)) @ Cn)  # noqa: E731
            self.overlap_kind = "proxy"
        Cibo = None
        for key, t in list(self.tracked.items()):
            if key.upper().startswith("IBO"):
                if Cibo is None:
                    from lobile.integrals import ibos

                    Cibo, q = ibos(np.array(self.numbers), new_coords, C[:, r.occupations > 0.5])
                    self.ibo = {"coords": new_coords.copy(), "C": Cibo, "q": q}
                ov = np.abs(t.coeffs @ X @ Cibo) if self.overlap_kind == "exact" else np.abs(t.coeffs @ Cibo)
                j = int(np.argmax(ov))
                c = Cibo[:, j]
                if t.coeffs @ c < 0:
                    c = -c
                self.tracked[key] = Tracked(t.label, j, c.copy(), float(ov[j]))
                continue
            ov = proj(t.coeffs)
            j = int(np.argmax(ov))
            c = C[:, j]
            if t.coeffs @ c < 0:  # phase: same-geometry-ish sign test is fine for small steps
                c = -c
            self.tracked[key] = Tracked(t.label, j, c.copy(), float(ov[j]))

    def resolve(self, label: str) -> Tracked:
        """Index and phase-aligned coefficients for a label, starting tracking if new."""
        r = self.result
        if r is None:
            raise RuntimeError("no calculation yet")
        if label in self.tracked:
            return self.tracked[label]
        if label.upper().startswith("IBO"):
            k = int(label.split(":")[1])
            ib = self.ibos()
            c = ib["C"][:, k].copy()
            if c[np.argmax(np.abs(c))] < 0:
                c = -c
            t = Tracked(label, k, c)
            self.tracked[label] = t
            return t
        idx = index_for_label(r, label)
        c = r.coefficients[:, idx].copy()
        # deterministic initial phase: largest coefficient positive
        if c[np.argmax(np.abs(c))] < 0:
            c = -c
        t = Tracked(label, idx, c)
        self.tracked[label] = t
        return t


def _session_ibos(self) -> dict:
    """IBOs for the current geometry (cached per geometry)."""
    from lobile.integrals import ibos

    if self.ibo is not None and np.array_equal(self.ibo["coords"], self.coords):
        return self.ibo
    r = self.result
    occ = r.coefficients[:, r.occupations > 0.5]
    C, q = ibos(np.array(self.numbers), self.coords, occ)
    self.ibo = {"coords": self.coords.copy(), "C": C, "q": q}
    return self.ibo


Session.ibos = _session_ibos


def index_for_label(r: tb.TBResult, label: str) -> int:
    label = label.strip().upper()
    if label.startswith("#"):
        return int(label[1:])
    h = r.homo
    if label == "HOMO":
        return h
    if label == "LUMO":
        return h + 1
    if label.startswith("HOMO-"):
        return h - int(label[5:])
    if label.startswith("LUMO+"):
        return h + 1 + int(label[5:])
    raise ValueError(f"unknown orbital label {label!r}")


def orbital_label(r: tb.TBResult, idx: int) -> str:
    h = r.homo
    if idx == h:
        return "HOMO"
    if idx == h + 1:
        return "LUMO"
    if idx < h:
        return f"HOMO-{h - idx}"
    return f"LUMO+{idx - h - 1}"


def _mesh(values: np.ndarray, level: float, grid: basis.Grid) -> dict | None:
    if values.max() < level:
        return None
    try:
        v, f, n, _ = marching_cubes(values, level=level, spacing=(grid.spacing,) * 3,
                                    gradient_direction="ascent")
    except (ValueError, RuntimeError):
        return None
    v = (v + grid.origin) * BOHR_TO_ANGSTROM
    # normals point outward from the positive region
    n = -n
    return {
        "vertices": np.round(v, 3).ravel().tolist(),
        "normals": np.round(n, 3).ravel().tolist(),
        "faces": f.astype(int).ravel().tolist(),
    }


def isosurfaces(
    mol: Molecule,
    coeffs: np.ndarray,
    *,
    iso: float = 0.05,
    spacing: float = 0.3,
    max_points: int = 72,
    pad: float = 5.0,
) -> dict:
    t0 = time.time()
    grid = basis.Grid.around(mol.coords, pad=pad, spacing=spacing, max_points=max_points)
    vals = basis.mo_on_grid_fast(mol.numbers, mol.coords, coeffs, grid)
    t1 = time.time()
    out = {
        "positive": _mesh(vals, iso, grid),
        "negative": _mesh(-vals, iso, grid),
        "grid": {"shape": list(grid.shape), "spacing_bohr": grid.spacing},
        "seconds_grid": round(t1 - t0, 3),
        "seconds_mesh": round(time.time() - t1, 3),
    }
    return out


def orbital_table(r: tb.TBResult, window: int = 6) -> list[dict]:
    h = r.homo
    lo, hi = max(0, h - window + 1), min(len(r.orbital_energies), h + 1 + window)
    rows = []
    for k in range(lo, hi):
        rows.append({
            "index": k,
            "label": orbital_label(r, k),
            "energy_ev": round(float(r.orbital_energies[k] * HARTREE_TO_EV), 3),
            "occupation": round(float(r.occupations[k]), 3),
        })
    return rows


def atom_contributions(r: tb.TBResult, numbers, idx: int) -> list[float]:
    """Per-atom share of an MO, Lowdin-free proxy: sum of squared coefficients per atom.

    PROXY: the real quantity needs the AO overlap (Mulliken/Lowdin). In GFN2's minimal basis the
    squared-coefficient share is close for valence orbitals but not exact.
    """
    c = r.coefficients[:, idx]
    out, pos = [], 0
    for z in numbers:
        k = sum(2 * sh.l + 1 for sh in basis.shells_for(int(z)))
        out.append(float((c[pos : pos + k] ** 2).sum()))
        pos += k
    s = sum(out) or 1.0
    return [round(v / s, 4) for v in out]
