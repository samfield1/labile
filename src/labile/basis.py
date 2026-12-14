"""GFN1-/GFN2-xTB basis functions in real space, so orbitals can be drawn.

tblite returns MO coefficients but not the basis. The basis is per element and fixed by the
method (GFN1 and GFN2 differ: GFN1 gives H a 1s + 2s pair, GFN2 a single 1s), so it is pulled once
per element and method from an xtb Molden file (`--gfn 1` or `--gfn 2`) and cached under
`~/.cache/labile/gfn<n>-basis.json`. xtb writes the contracted Gaussians it actually uses in the
`[GTO]` block.

Which basis is active is a context variable (`use`, `using`), set by `tb.singlepoint` and the live
session, so coefficients and basis can't silently disagree. IPEA1-xTB has its own, larger basis
(21 AOs on formamide vs 18 for GFN1) that xtb does not export, so orbitals are not drawn for it.

AO order follows tblite: per shell, s; p as (y, z, x), i.e. real spherical m = -1, 0, +1; d as
m = -2..2, i.e. (xy, yz, z2, xz, x2-y2). Verified against xtb's own Molden coefficients for
formamide (identical up to a global sign), for both GFN1 and GFN2 (2026-12-12).
"""

from __future__ import annotations

import contextvars
import json
import shutil
import subprocess
import tempfile
from contextlib import contextmanager
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from labile.elements import ANGSTROM_TO_BOHR, symbol_of

CACHE_DIR = Path.home() / ".cache" / "labile"
_LEVEL: contextvars.ContextVar[int] = contextvars.ContextVar("labile_basis_level", default=1)
_SHELLS: dict[tuple[int, int], list] = {}


def level_of(method: str | None) -> int:
    """GFN basis level for a method label: 1 for GFN1-xTB, 2 for GFN2-xTB, 0 = no basis (IPEA1)."""
    m = (method or "").upper()
    if m.startswith("IPEA"):
        return 0
    return 1 if m.startswith("GFN1") else 2


def use(method: str | None) -> None:
    """Make `method`'s basis the active one in the current context (request/thread)."""
    _LEVEL.set(level_of(method))


@contextmanager
def using(method: str | None):
    tok = _LEVEL.set(level_of(method))
    try:
        yield
    finally:
        _LEVEL.reset(tok)


def current() -> int:
    return _LEVEL.get()


def _cache_path(level: int) -> Path:
    return CACHE_DIR / f"gfn{level}-basis.json"
L_OF = {"s": 0, "p": 1, "d": 2, "f": 3}


@dataclass(slots=True)
class Shell:
    l: int
    exps: np.ndarray
    coefs: np.ndarray  # normalised so the contracted function has unit norm


def _parse_gto_first_atom(text: str) -> list[tuple[int, list[float], list[float]]]:
    lines = text.splitlines()
    start = next(i for i, ln in enumerate(lines) if ln.strip().lower() == "[gto]")
    shells = []
    i = start + 1
    # first line is "atom_index 0"
    i += 1
    while i < len(lines):
        p = lines[i].split()
        if not p:
            break
        if p[0].lower() in L_OF:
            nprim = int(p[1])
            exps, cs = [], []
            for k in range(nprim):
                e, c = lines[i + 1 + k].replace("D", "E").split()[:2]
                exps.append(float(e))
                cs.append(float(c))
            shells.append((L_OF[p[0].lower()], exps, cs))
            i += nprim + 1
        else:
            break
    return shells


def _fetch_element(z: int, level: int) -> list[tuple[int, list[float], list[float]]]:
    exe = shutil.which("xtb")
    if exe is None:
        raise RuntimeError(f"xtb is needed once per element to read the GFN{level} basis")
    with tempfile.TemporaryDirectory(prefix="labile-basis-") as tmp:
        t = Path(tmp)
        (t / "a.xyz").write_text(f"1\n\n{symbol_of(z)} 0 0 0\n")
        uhf = z % 2
        subprocess.run(
            [exe, "a.xyz", "--gfn", str(level), "--uhf", str(uhf), "--molden"],
            cwd=t, capture_output=True, text=True, timeout=120, check=False,
            env={"OMP_NUM_THREADS": "1", "PATH": "/usr/local/bin:/usr/bin:/bin"},
        )
        molden = t / "molden.input"
        if not molden.exists():
            raise RuntimeError(f"xtb wrote no Molden file for element {z}")
        return _parse_gto_first_atom(molden.read_text())


def _load_cache(level: int) -> dict:
    path = _cache_path(level)
    if path.exists():
        return json.loads(path.read_text())
    return {}


def _primitive_overlap(a: np.ndarray, l: int) -> np.ndarray:
    """<g_a|g_b> for normalised same-centre primitives of angular momentum l."""
    s = np.sqrt(np.outer(a, a))
    return (2 * s / np.add.outer(a, a)) ** (l + 1.5)


def shells_for(z: int, level: int | None = None) -> list[Shell]:
    """Contracted shells of element z in the active (or given) GFN basis."""
    level = current() if level is None else level
    if level == 0:
        raise ValueError("orbitals can't be drawn for IPEA1-xTB: its basis isn't exported by xtb; "
                         "use GFN1-xTB or GFN2-xTB for orbitals")
    hit = _SHELLS.get((level, z))
    if hit is not None:
        return hit
    cache = _load_cache(level)
    key = str(z)
    if key not in cache:
        cache[key] = _fetch_element(z, level)
        CACHE_DIR.mkdir(parents=True, exist_ok=True)
        _cache_path(level).write_text(json.dumps(cache))
    out = []
    for l, exps, cs in cache[key]:
        e = np.array(exps)
        # xtb's Molden coefficients multiply UNnormalised primitives; convert to coefficients
        # of normalised primitives. Checked: C^T S C = 1 to 3 decimals on a grid (formamide).
        c = np.array(cs) / _prim_norm(e, l)
        norm = float(c @ _primitive_overlap(e, l) @ c)
        out.append(Shell(l, e, c / np.sqrt(norm)))
    _SHELLS[(level, z)] = out
    return out


def _prim_norm(a: np.ndarray, l: int) -> np.ndarray:
    """Normalisation of a Cartesian x^l-type Gaussian primitive."""
    return (2 * a / np.pi) ** 0.75 * (4 * a) ** (l / 2) / np.sqrt(_double_fact(2 * l - 1))


def _radial(shell: Shell, r2: np.ndarray) -> np.ndarray:
    pref = _prim_norm(shell.exps, shell.l)
    return np.exp(-np.multiply.outer(r2, shell.exps)) @ (shell.coefs * pref)


def _double_fact(n: int) -> int:
    return 1 if n <= 0 else n * _double_fact(n - 2)


def _angular(l: int, x, y, z) -> list[np.ndarray]:
    if l == 0:
        return [np.ones_like(x)]
    if l == 1:
        return [y, z, x]
    if l == 2:
        s3 = np.sqrt(3.0)
        return [s3 * x * y, s3 * y * z, (2 * z * z - x * x - y * y) / 2, s3 * x * z,
                s3 / 2 * (x * x - y * y)]
    raise NotImplementedError("f functions do not occur in GFN1/GFN2 for supported elements")


def ao_values(numbers, coords_ang, points_bohr: np.ndarray) -> np.ndarray:
    """(npoints, nao) AO values at points (Bohr)."""
    centres = np.asarray(coords_ang, dtype=float) * ANGSTROM_TO_BOHR
    cols = []
    for z, c in zip(numbers, centres):
        d = points_bohr - c
        x, y, zz = d[:, 0], d[:, 1], d[:, 2]
        r2 = x * x + y * y + zz * zz
        for sh in shells_for(int(z)):
            rad = _radial(sh, r2)
            for ang in _angular(sh.l, x, y, zz):
                cols.append(rad * ang)
    return np.stack(cols, axis=1)


def nao(numbers) -> int:
    return sum(2 * sh.l + 1 for z in numbers for sh in shells_for(int(z)))


@dataclass(slots=True)
class Grid:
    origin: np.ndarray  # Bohr
    spacing: float  # Bohr
    shape: tuple[int, int, int]

    @classmethod
    def around(cls, coords_ang, *, pad: float = 4.0, spacing: float = 0.3, max_points=90):
        c = np.asarray(coords_ang) * ANGSTROM_TO_BOHR
        lo = c.min(axis=0) - pad
        hi = c.max(axis=0) + pad
        span = hi - lo
        h = max(spacing, float(span.max()) / (max_points - 1))
        shape = tuple(int(np.ceil(s / h)) + 1 for s in span)
        return cls(lo, h, shape)

    def points(self) -> np.ndarray:
        ax = [self.origin[k] + self.spacing * np.arange(self.shape[k]) for k in range(3)]
        X, Y, Z = np.meshgrid(*ax, indexing="ij")
        return np.stack([X.ravel(), Y.ravel(), Z.ravel()], axis=1)


def mo_on_grid(numbers, coords_ang, coefficients: np.ndarray, grid: Grid, chunk=200_000):
    """Values of one or more MOs on a grid. coefficients: (nao,) or (nao, k)."""
    pts = grid.points()
    C = coefficients if coefficients.ndim == 2 else coefficients[:, None]
    out = np.empty((pts.shape[0], C.shape[1]))
    for s in range(0, pts.shape[0], chunk):
        out[s : s + chunk] = ao_values(numbers, coords_ang, pts[s : s + chunk]) @ C
    vals = out.reshape(*grid.shape, C.shape[1])
    return vals[..., 0] if coefficients.ndim == 1 else vals


def write_cube(path, numbers, coords_ang, grid: Grid, values: np.ndarray, comment="labile") -> None:
    c = np.asarray(coords_ang) * ANGSTROM_TO_BOHR
    lines = [comment, f"MO values, GFN{current()}-xTB", f"{len(numbers):5d} " + " ".join(
        f"{v:12.6f}" for v in grid.origin)]
    for k in range(3):
        vec = [0.0, 0.0, 0.0]
        vec[k] = grid.spacing
        lines.append(f"{grid.shape[k]:5d} " + " ".join(f"{v:12.6f}" for v in vec))
    for z, p in zip(numbers, c):
        lines.append(f"{int(z):5d} {float(z):12.6f} " + " ".join(f"{v:12.6f}" for v in p))
    flat = values.reshape(grid.shape)
    body = []
    for i in range(grid.shape[0]):
        for j in range(grid.shape[1]):
            row = flat[i, j]
            for s in range(0, len(row), 6):
                body.append(" ".join(f"{v:13.5e}" for v in row[s : s + 6]))
    Path(path).write_text("\n".join(lines + body) + "\n")


_MOLDEN_L = {0: "s", 1: "p", 2: "d"}


def write_molden(path, numbers, coords_ang, coefficients, energies, occupations, title="labile"):
    """Molden file from tblite output, for IboView, Multiwfn, Avogadro, IQmol, Jmol.

    Molden order is p (x, y, z) and spherical d ([5D]: d0, d+1, d-1, d+2, d-2). Contraction
    coefficients are written the way xtb writes them (multiplying unnormalised primitives).
    """
    c = np.asarray(coords_ang) * ANGSTROM_TO_BOHR
    out = ["[Molden Format]", f"[Title]\n{title}", "[Atoms] AU"]
    for k, (z, p) in enumerate(zip(numbers, c), 1):
        out.append(f"{symbol_of(int(z)):<2} {k:5d} {int(z):4d} {p[0]:16.10f} {p[1]:16.10f} {p[2]:16.10f}")
    out.append("[GTO]")
    perm = []
    pos = 0
    has_d = False
    for k, z in enumerate(numbers, 1):
        out.append(f"{k:5d} 0")
        for sh in shells_for(int(z)):
            out.append(f" {_MOLDEN_L[sh.l]} {len(sh.exps):4d} 1.00")
            for e, co in zip(sh.exps, sh.coefs * _prim_norm(sh.exps, sh.l)):
                out.append(f"  {e:18.10e} {co:18.10e}")
            if sh.l == 0:
                perm += [pos]
            elif sh.l == 1:
                perm += [pos + 2, pos, pos + 1]  # x y z from (y z x)
            else:
                has_d = True
                # molden 5D: d0, d+1, d-1, d+2, d-2 from tblite (-2,-1,0,1,2)
                perm += [pos + 2, pos + 3, pos + 1, pos + 4, pos]
            pos += 2 * sh.l + 1
        out.append("")
    if has_d:
        out.insert(out.index("[GTO]"), "[5D]")
    out.append("[MO]")
    C = np.asarray(coefficients)[perm]
    for m in range(C.shape[1]):
        out.append("Sym= a")
        out.append(f"Ene= {energies[m]:.8f}")
        out.append("Spin= Alpha")
        out.append(f"Occup= {occupations[m]:.6f}")
        for a in range(C.shape[0]):
            out.append(f"{a + 1:6d} {C[a, m]:16.10f}")
    Path(path).write_text("\n".join(out) + "\n")


def mo_on_grid_fast(numbers, coords_ang, coefficients: np.ndarray, grid: Grid,
                    threshold: float = 1e-4) -> np.ndarray:
    """One MO on a grid, evaluating each shell only inside its own cutoff box.

    Same values as `mo_on_grid` (to `threshold` times the largest coefficient), typically
    10-30x faster for molecules larger than the shell extent. This is what makes live orbitals
    during a drag feasible.
    """
    c = np.asarray(coefficients, dtype=float)
    centres = np.asarray(coords_ang, dtype=float) * ANGSTROM_TO_BOHR
    _nx, _ny, _nz = grid.shape
    axes = [grid.origin[k] + grid.spacing * np.arange(grid.shape[k]) for k in range(3)]
    out = np.zeros(grid.shape)
    pos = 0
    for z, ctr in zip(numbers, centres):
        for sh in shells_for(int(z)):
            nf = 2 * sh.l + 1
            cs = c[pos : pos + nf]
            pos += nf
            cmax = float(np.abs(cs).max())
            if cmax < 1e-8:
                continue
            amin = float(sh.exps.min())
            # radius where the most diffuse primitive drops below threshold/cmax (r^l ignored ~ ok)
            rc = np.sqrt(max(np.log(cmax / threshold), 1.0) / amin) + 1.0
            sl = []
            for k in range(3):
                lo = int(max(0, np.floor((ctr[k] - rc - grid.origin[k]) / grid.spacing)))
                hi = int(min(grid.shape[k], np.ceil((ctr[k] + rc - grid.origin[k]) / grid.spacing) + 1))
                sl.append(slice(lo, hi))
            if any(s.stop <= s.start for s in sl):
                continue
            x = (axes[0][sl[0]] - ctr[0])[:, None, None]
            y = (axes[1][sl[1]] - ctr[1])[None, :, None]
            zz = (axes[2][sl[2]] - ctr[2])[None, None, :]
            r2 = x * x + y * y + zz * zz
            pref = _prim_norm(sh.exps, sh.l) * sh.coefs
            rad = np.zeros_like(r2)
            for a, w in zip(sh.exps, pref):
                rad += w * np.exp(-a * r2)
            angs = _angular(sh.l, x, y, zz)
            acc = np.zeros_like(r2)
            for coef, ang in zip(cs, angs):
                if coef != 0.0:
                    acc += coef * ang
            out[sl[0], sl[1], sl[2]] += rad * acc
    return out


def ao_blocks(numbers, coords_ang, grid: Grid, threshold: float = 1e-4, cref: float = 2.0) -> list:
    """Per-shell AO values on the grid, each inside its own cutoff box, for reuse across orbitals.

    The box radius is set as if the shell's coefficient were `cref` (normalised MO coefficients
    in the GFN2 minimal basis rarely exceed ~1.5), so `mo_from_blocks` with any orbital matches
    `mo_on_grid_fast` to about `threshold`. Stored float32; consumed by `ao_matrix`.
    """
    centres = np.asarray(coords_ang, dtype=float) * ANGSTROM_TO_BOHR
    axes = [grid.origin[k] + grid.spacing * np.arange(grid.shape[k]) for k in range(3)]
    blocks, pos = [], 0
    for z, ctr in zip(numbers, centres):
        for sh in shells_for(int(z)):
            nf = 2 * sh.l + 1
            amin = float(sh.exps.min())
            rc = np.sqrt(max(np.log(cref / threshold), 1.0) / amin) + 1.0
            sl = []
            for k in range(3):
                lo = int(max(0, np.floor((ctr[k] - rc - grid.origin[k]) / grid.spacing)))
                hi = int(min(grid.shape[k], np.ceil((ctr[k] + rc - grid.origin[k]) / grid.spacing) + 1))
                sl.append(slice(lo, hi))
            if any(s.stop <= s.start for s in sl):
                pos += nf
                continue
            x = (axes[0][sl[0]] - ctr[0])[:, None, None]
            y = (axes[1][sl[1]] - ctr[1])[None, :, None]
            zz = (axes[2][sl[2]] - ctr[2])[None, None, :]
            r2 = x * x + y * y + zz * zz
            pref = _prim_norm(sh.exps, sh.l) * sh.coefs
            rad = np.zeros_like(r2)
            for a, w in zip(sh.exps, pref):
                rad += w * np.exp(-a * r2)
            vals = np.stack([np.broadcast_to(rad * ang, r2.shape) for ang in _angular(sh.l, x, y, zz)]).astype(np.float32)
            blocks.append((pos, nf, tuple(sl), vals))
            pos += nf
    return blocks


def ao_matrix(numbers, coords_ang, grid: Grid, threshold: float = 1e-4):
    """Sparse (grid points x AOs) matrix of AO values; an MO on the grid is then `A @ c`.

    Built once per geometry from `ao_blocks`; a matrix-vector product over ~10^7 non-zeros is
    tens of ms, which is what makes tabbing between orbitals interactive.
    """
    from scipy import sparse

    rows, cols, data = [], [], []
    idx = np.arange(int(np.prod(grid.shape)), dtype=np.int32).reshape(grid.shape)
    nao = 0
    for pos, nf, sl, vals in ao_blocks(numbers, coords_ang, grid, threshold):
        pts = idx[sl].ravel()
        for f in range(nf):
            v = vals[f].ravel()
            keep = np.abs(v) > threshold * 1e-2
            rows.append(pts[keep]); cols.append(np.full(int(keep.sum()), pos + f, dtype=np.int32)); data.append(v[keep])
    nao = sum(2 * sh.l + 1 for z in numbers for sh in shells_for(int(z)))
    return sparse.csr_matrix((np.concatenate(data), (np.concatenate(rows), np.concatenate(cols))),
                             shape=(idx.size, nao), dtype=np.float32)
