"""Live orbital service: GFN2 in-process, tracked orbitals, isosurface meshes.

One `Session` per browser tab. It remembers the previous frame's orbitals so that "HOMO" on the
screen is the same orbital frame to frame (commitment 2): identity by maximum overlap, sign by
phase alignment. Overlap here is the coefficient-space proxy (identity AO metric, see
`orbitals.overlap_matrix`): exact for zero displacement, good for small drags, degrades for big
jumps. A jump larger than `RETRACK_ANGSTROM` resets tracking to the index and says so.
"""

from __future__ import annotations

import base64
import time
from dataclasses import dataclass, field

import numpy as np
from skimage.measure import marching_cubes

from lobile import basis
from lobile.elements import BOHR_TO_ANGSTROM, HARTREE_TO_EV, HARTREE_TO_KCAL, symbol_of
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
    method: str = "GFN1-xTB"
    coords: np.ndarray | None = None
    result: tb.TBResult | None = None
    tracked: dict[str, Tracked] = field(default_factory=dict)
    history: list[dict] = field(default_factory=list)
    overlap_kind: str = "exact"
    ibo: dict | None = None  # {"coords": ..., "C": ..., "q": ...}
    solvent: str | None = None
    anti_pairs: dict = field(default_factory=dict)  # "ANTI:k" -> [i, j] (atoms of the antibond)

    def compute(self, mol: Molecule, method="GFN1-xTB", solvent=None) -> tb.TBResult:
        basis.use(method)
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
        if same and self.result is not None and self.solvent == solvent and np.array_equal(self.coords, mol.coords):
            return self.result  # nothing moved: keep the wavefunction, tracking and IBO caches
        r = tb.singlepoint(mol, method, solvent)
        self.solvent = solvent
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
            proj = lambda c: np.abs(c @ X @ C)
            self.overlap_kind = "exact"
        except Exception:  # noqa: BLE001
            Cn = C / np.linalg.norm(C, axis=0)
            proj = lambda c: np.abs((c / np.linalg.norm(c)) @ Cn)
            self.overlap_kind = "proxy"
        Cibo = None
        for key, t in list(self.tracked.items()):
            if key.upper().startswith("ANTI:"):
                # rebuild the antibonds of the same atom pair at the new geometry, keep the best match
                from lobile.integrals import bond_orbitals, ibos, orth_basis

                if Cibo is None:
                    Cibo, q = ibos(np.array(self.numbers), new_coords, C[:, r.occupations > 0.5])
                    self.ibo = {"coords": new_coords.copy(), "C": Cibo, "q": q}
                sh, smh, aoa = orth_basis(np.array(self.numbers), new_coords)
                pair = self.anti_pairs.get(key)
                cands = [d for d in bond_orbitals(np.array(self.numbers), new_coords, Cibo, self.ibo["q"], pair,
                                                  s_half=sh, aoatom=aoa) if d["xs"] is not None]
                if not cands:
                    del self.tracked[key]
                    continue
                cs = [smh @ d["xs"] for d in cands]
                ov = [abs(t.coeffs @ X @ c) if self.overlap_kind == "exact" else abs(t.coeffs @ c) for c in cs]
                j = int(np.argmax(ov))
                c = cs[j] if t.coeffs @ cs[j] >= 0 else -cs[j]
                self.tracked[key] = Tracked(t.label, cands[j]["ibo"], c.copy(), float(ov[j]))
                continue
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
        if label.upper().startswith("ANTI:"):
            k = int(label.split(":")[1])
            d = self._bond_entry(k)
            c = self._orth()["smh"] @ d["xs"]
            if c[np.argmax(np.abs(c))] < 0:
                c = -c
            self.anti_pairs[label] = d["atoms"]
            t = Tracked(label, k, c)
            self.tracked[label] = t
            return t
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


def _session_orth(self) -> dict:
    """S^(1/2), S^(-1/2), AO->atom map and the orthogonal-basis Fock matrix (cached per geometry)."""
    from lobile.integrals import fock_orth, orth_basis

    if getattr(self, "_orth_cache", None) is not None and np.array_equal(self._orth_cache["coords"], self.coords):
        return self._orth_cache
    sh, smh, aoa = orth_basis(np.array(self.numbers), self.coords)
    r = self.result
    self._orth_cache = {"coords": self.coords.copy(), "sh": sh, "smh": smh, "aoatom": aoa,
                        "F": fock_orth(sh, r.coefficients, r.orbital_energies)}
    return self._orth_cache


def _session_bond_orbitals(self, atoms) -> list[dict]:
    """Bonding / antibonding / lone-pair orbitals on the selected atoms, labelled for the UI."""
    from lobile.integrals import bond_orbitals

    ib, o = self.ibos(), self._orth()
    sym = [symbol_of(int(z)) for z in self.numbers]
    name = lambda d: "–".join(f"{sym[a]}{a + 1}" for a in d["atoms"])
    greek = {"sigma": "σ", "pi": "π", "n": "n"}
    out = []
    for d in bond_orbitals(np.array(self.numbers), self.coords, ib["C"], ib["q"], atoms,
                           s_half=o["sh"], aoatom=o["aoatom"]):
        e = float(d["x"] @ o["F"] @ d["x"]) * HARTREE_TO_EV
        out.append({"label": f"IBO:{d['ibo']}", "name": f"{greek[d['kind']]}({name(d)})", "kind": d["kind"],
                    "occupied": True, "energy_ev": round(e, 3), "pol": d["pol"], "atoms": d["atoms"]})
        if d["xs"] is not None:
            es = float(d["xs"] @ o["F"] @ d["xs"]) * HARTREE_TO_EV
            out.append({"label": f"ANTI:{d['ibo']}", "name": f"{greek[d['kind']]}*({name(d)})", "kind": d["kind"] + "*",
                        "occupied": False, "energy_ev": round(es, 3), "pol": d["pol"][::-1], "atoms": d["atoms"]})
    return out


def _session_bond_entry(self, k: int) -> dict:
    """The two-centre decomposition of IBO k (for building its antibond)."""
    from lobile.integrals import bond_orbitals

    ib, o = self.ibos(), self._orth()
    pair = sorted(int(a) for a in np.argsort(-ib["q"][k])[:2])
    for d in bond_orbitals(np.array(self.numbers), self.coords, ib["C"], ib["q"], pair,
                           s_half=o["sh"], aoatom=o["aoatom"]):
        if d["ibo"] == k and d["xs"] is not None:
            return d
    raise ValueError(f"IBO {k} is not a two-centre bond; it has no antibond")


def _session_orbital_vector(self, label: str) -> np.ndarray:
    """Orthogonal-basis vector of a tracked/bond orbital label (for couplings)."""
    t = self.resolve(label)
    return self._orth()["sh"] @ t.coeffs


def _session_donor_acceptor(self, donor: str, acceptor: str) -> dict:
    """NBO-style E(2) proxy between two orbital labels on the current GFN2 wavefunction."""
    from lobile.integrals import e2

    o = self._orth()
    d = e2(o["F"], self._orbital_vector(donor), self._orbital_vector(acceptor))
    return {"F_da_kcal": round(d["F_da"] * HARTREE_TO_KCAL, 2), "E2_kcal": round(d["E2"] * HARTREE_TO_KCAL, 2),
            "e_donor_ev": round(d["e_donor"] * HARTREE_TO_EV, 3), "e_acceptor_ev": round(d["e_acceptor"] * HARTREE_TO_EV, 3),
            "method": f"{self.result.method}, NBO-style E(2) proxy (IBO bonds, two-hybrid antibonds)"}


def _session_orbital_info(self, label: str, t: Tracked) -> dict:
    """Energy (eV), occupation and display name for any label the UI can show."""
    r = self.result
    up = label.upper()
    if up.startswith(("IBO", "ANTI:")):
        x = self._orth()["sh"] @ t.coeffs
        e = float(x @ self._orth()["F"] @ x) * HARTREE_TO_EV
        return {"energy_ev": round(e, 3), "occupation": 2.0 if up.startswith("IBO") else 0.0, "now_called": label}
    return {"energy_ev": round(float(r.orbital_energies[t.index] * HARTREE_TO_EV), 3),
            "occupation": float(r.occupations[t.index]), "now_called": orbital_label(r, t.index)}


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
Session._orth = _session_orth
Session.bond_orbitals = _session_bond_orbitals
Session._bond_entry = _session_bond_entry
Session._orbital_vector = _session_orbital_vector
Session.donor_acceptor = _session_donor_acceptor
Session.orbital_info = _session_orbital_info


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
    # base64 typed arrays: JSON float lists cost ~10x the marching cubes to encode and parse
    b64 = lambda a: base64.b64encode(np.ascontiguousarray(a).tobytes()).decode()
    return {
        "vertices": b64(v.astype("<f4")),
        "normals": b64(n.astype("<f4")),
        "faces": b64(f.astype("<u4")),
        "encoding": "base64-f32-f32-u32",
    }


_AO: dict = {}  # geometry key -> (grid, sparse AO matrix) or None (seen once)


def _grid_blocks(mol: Molecule, pad: float, spacing: float, max_points: int):
    """Grid, plus a sparse AO-on-grid matrix once the same geometry is asked for twice.

    Switching orbitals at a fixed geometry is then a 5-20 ms matrix-vector product. A drag asks
    for each geometry once, so it keeps the cheaper direct evaluation (A would cost ~0.5 s).
    """
    key = (basis.current(), mol.numbers.tobytes(), np.round(mol.coords, 6).tobytes(), pad, spacing,
           max_points)
    grid = basis.Grid.around(mol.coords, pad=pad, spacing=spacing, max_points=max_points)
    if key not in _AO:
        while len(_AO) >= 4:
            _AO.pop(next(iter(_AO)))
        _AO[key] = None
        return grid, None
    if _AO[key] is None:
        _AO[key] = basis.ao_matrix(mol.numbers, mol.coords, grid)
    return grid, _AO[key]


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
    grid, A = _grid_blocks(mol, pad, spacing, max_points)
    if A is None:
        vals = basis.mo_on_grid_fast(mol.numbers, mol.coords, coeffs, grid)
    else:
        vals = (A @ np.asarray(coeffs, dtype=np.float32)).reshape(grid.shape).astype(float)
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

    PROXY: the real quantity needs the AO overlap (Mulliken/Lowdin). In the GFN minimal bases the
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
