"""Quick clean: from a sketched geometry with float bond orders to a transition-state-like structure.

The idea, in three moves:

1. **Bond order to distance.** Every bond the user marked partial gets a target length from the
   Pauling relation r(n) = r1 - c ln n, with r1 the sum of single-bond covalent radii. Pauling's
   c is 0.3 A for integer orders (gives C=C 1.33, C#C 1.21, correct). For forming bonds at a
   transition state the effective c is a fitted convention, not physics: see `PAULING_C` and
   `fit_pauling`. This pair (r1, c) is the smallest possible "force field with partial bonds".
2. **Restrained relaxation.** Harmonic restraints hold those distances (plus any user restraints
   on lengths, angles, dihedrals) while GFN2-xTB relaxes everything else. A second or two.
3. **Saddle refine (optional).** Sella, starting from the restrained structure, with the
   restrained coordinates seeding the reaction mode. Then a finite-difference Hessian to count
   imaginary modes.

Every energy out of here carries a method label; the restraint energy is reported separately
and never added to a reported energy.
"""

from __future__ import annotations

import math
import time
from collections.abc import Callable, Iterator
from dataclasses import dataclass, field

import numpy as np

from labile.bonds import PARTIAL_HI
from labile.elements import (
    ANGSTROM_TO_BOHR,
    BOHR_TO_ANGSTROM,
    HARTREE_TO_EV,
    HARTREE_TO_KCAL,
    covalent_radius,
    mass,
)
from labile.engines import tb
from labile.molecule import Molecule

#: Pauling's constant for integer bond orders (A). Correct for C-C single/double/triple.
PAULING_C_INTEGER = 0.30
#: Effective c for partial (forming/breaking) bonds. A CONVENTION fitted to TS geometries; see
#: fit_pauling() and benchmarks/LOG.md for the data behind the current value.
PAULING_C = 0.50
#: Per element-pair overrides (r1, c), key sorted (Z1, Z2). Fitted by benchmarks/fit_pauling.py
#: to GFN2 Wiberg orders of 34 partial bonds at the Boger/Houk M06-2X TS geometries
#: (doi 10.1021/jacs.2c03726): C-N 0.51 A (rms 0.04), N-N 0.76 (rms 0.03), N-H 0.31 (rms 0.01),
#: pooled 0.50 (rms 0.09). Pauling's 0.30 gave rms 0.18 A on the same data. These were fitted on
#: the benchmark set itself; treat them as a calibration, not a validated transferable constant.
PAIR_PARAMS: dict[tuple[int, int], tuple[float, float]] = {
    (6, 7): (0.75 + 0.71, 0.51),
    (7, 7): (0.71 + 0.71, 0.76),
    (1, 7): (0.32 + 0.71, 0.31),
}

EV_PER_A2_PER_HARTREE_PER_BOHR2 = HARTREE_TO_EV / BOHR_TO_ANGSTROM**2


def pauling_distance(z1: int, z2: int, order: float, c: float | None = None) -> float:
    """Target length (A) for a bond of float order between elements z1 and z2."""
    key = (min(z1, z2), max(z1, z2))
    r1 = covalent_radius(z1) + covalent_radius(z2)
    cc = PAULING_C_INTEGER if order >= PARTIAL_HI else PAULING_C
    if key in PAIR_PARAMS and order < PARTIAL_HI:
        r1, cc = PAIR_PARAMS[key]
    if c is not None:
        cc = c
    order = max(order, 1e-3)
    return r1 - cc * math.log(order)


def pauling_order(z1: int, z2: int, r: float, c: float | None = None) -> float:
    key = (min(z1, z2), max(z1, z2))
    r1 = covalent_radius(z1) + covalent_radius(z2)
    cc = PAULING_C if c is None else c
    if key in PAIR_PARAMS and c is None:
        r1, cc = PAIR_PARAMS[key]
    return math.exp(-(r - r1) / cc)


# -- restraints -------------------------------------------------------------------


@dataclass(slots=True)
class Restraint:
    """Harmonic restraint. kind: 'distance' (A), 'angle' (deg), 'dihedral' (deg)."""

    kind: str
    atoms: tuple[int, ...]
    target: float
    k: float = 5.0  # eV/A^2 for distance, eV/rad^2 for angles
    source: str = "user"  # 'user' | 'partial-bond'

    def to_json(self) -> dict:
        return {"kind": self.kind, "atoms": list(self.atoms), "target": self.target, "k": self.k,
                "source": self.source}

    @classmethod
    def from_json(cls, d: dict) -> Restraint:
        return cls(d["kind"], tuple(int(a) for a in d["atoms"]), float(d["target"]),
                   float(d.get("k", 5.0)), d.get("source", "user"))


def _dist(x, i, j):
    v = x[i] - x[j]
    r = float(np.linalg.norm(v))
    return r, v / max(r, 1e-12)


def _angle_and_grad(x, i, j, k):
    a = x[i] - x[j]
    b = x[k] - x[j]
    na, nb = np.linalg.norm(a), np.linalg.norm(b)
    cos = float(np.clip(a @ b / (na * nb), -1.0, 1.0))
    th = math.acos(cos)
    s = max(math.sin(th), 1e-8)
    gi = -(b / (na * nb) - cos * a / na**2) / s
    gk = -(a / (na * nb) - cos * b / nb**2) / s
    return th, gi, -gi - gk, gk


def dihedral(x, i, j, k, l) -> float:
    b0 = x[i] - x[j]
    b1 = x[k] - x[j]
    b2 = x[l] - x[k]
    b1n = b1 / np.linalg.norm(b1)
    v = b0 - (b0 @ b1n) * b1n
    w = b2 - (b2 @ b1n) * b1n
    xx = v @ w
    yy = np.cross(b1n, v) @ w
    return math.atan2(yy, xx)


def _dihedral_grad(x, i, j, k, l, h: float = 1e-6):
    """Dihedral and its gradient by central differences on the four atoms (cheap, robust)."""
    phi = dihedral(x, i, j, k, l)
    grads = []
    for a in (i, j, k, l):
        g = np.zeros(3)
        for d in range(3):
            xp = x.copy()
            xp[a, d] += h
            xm = x.copy()
            xm[a, d] -= h
            dp = (dihedral(xp, i, j, k, l) - dihedral(xm, i, j, k, l) + math.pi) % (2 * math.pi)
            g[d] = (dp - math.pi) / (2 * h)
        grads.append(g)
    return (phi, *grads)


def restraint_energy_forces(restraints: list[Restraint], x: np.ndarray):
    """Energy (eV) and forces (eV/A) of all restraints at coordinates x (A)."""
    e = 0.0
    f = np.zeros_like(x)
    for r in restraints:
        if r.kind == "distance":
            i, j = r.atoms
            d, u = _dist(x, i, j)
            dd = d - r.target
            e += r.k * dd * dd
            f[i] -= 2 * r.k * dd * u
            f[j] += 2 * r.k * dd * u
        elif r.kind == "angle":
            i, j, k = r.atoms
            th, gi, gj, gk = _angle_and_grad(x, i, j, k)
            dd = th - math.radians(r.target)
            e += r.k * dd * dd
            f[i] -= 2 * r.k * dd * gi
            f[j] -= 2 * r.k * dd * gj
            f[k] -= 2 * r.k * dd * gk
        elif r.kind == "dihedral":
            i, j, k, l = r.atoms
            phi, gi, gj, gk, gl = _dihedral_grad(x, i, j, k, l)
            dd = (phi - math.radians(r.target) + math.pi) % (2 * math.pi) - math.pi
            e += r.k * dd * dd
            for a, g in zip((i, j, k, l), (gi, gj, gk, gl)):
                f[a] -= 2 * r.k * dd * g
    return e, f


def partial_bond_restraints(
    mol: Molecule, *, k: float = 10.0, c: float | None = None, hi: float = PARTIAL_HI
) -> list[Restraint]:
    """One distance restraint per bond whose order is below `hi` (the partial ones)."""
    out = []
    for (i, j), o in mol.bonds.items():
        if 0 < o < hi:
            t = pauling_distance(int(mol.numbers[i]), int(mol.numbers[j]), o, c)
            out.append(Restraint("distance", (i, j), t, k, "partial-bond"))
    return out


# -- potential: GFN2 + restraints ----------------------------------------------------


class Potential:
    """Energy/forces in eV and eV/A, GFN2 (or GFN1) plus restraints. Counts calls."""

    def __init__(self, mol: Molecule, restraints: list[Restraint], method="GFN1-xTB",
                 solvent=None):
        self.mol = mol
        self.restraints = restraints
        self.calc = tb.calculator_for(mol, method, solvent)
        self.calls = 0
        self.last: tb.TBResult | None = None
        self.last_restraint_e = 0.0

    def __call__(self, x: np.ndarray):
        self.calls += 1
        r = self.calc.compute(x)
        self.last = r
        e = r.energy * HARTREE_TO_EV
        f = r.forces_ev_per_a
        er, fr = restraint_energy_forces(self.restraints, x)
        self.last_restraint_e = er
        return e + er, f + fr


# -- optimiser ---------------------------------------------------------------------


@dataclass(slots=True)
class Frame:
    step: int
    coords: np.ndarray
    energy_hartree: float  # unrestrained, method energy
    restraint_ev: float
    fmax: float
    method: str


@dataclass
class OptResult:
    mol: Molecule
    frames: list[Frame] = field(default_factory=list)
    converged: bool = False
    calls: int = 0
    seconds: float = 0.0
    method: str = "GFN1-xTB"
    energy_hartree: float = float("nan")
    wbo: dict = field(default_factory=dict)
    note: str = ""

    def to_json(self) -> dict:
        return {
            "molecule": self.mol.to_json(),
            "converged": self.converged,
            "calls": self.calls,
            "seconds": round(self.seconds, 3),
            "method": self.method,
            "energy_hartree": self.energy_hartree,
            "steps": len(self.frames),
            "wbo": [{"i": i, "j": j, "order": round(o, 3)} for (i, j), o in self.wbo.items()],
            "note": self.note,
        }


def fire_lbfgs(
    pot: Potential,
    x0: np.ndarray,
    *,
    fmax: float = 0.02,
    max_steps: int = 400,
    max_step: float = 0.2,
    memory: int = 20,
    frozen: list[int] | None = None,
    callback: Callable[[Frame], None] | None = None,
) -> tuple[np.ndarray, list[Frame], bool]:
    """L-BFGS in Cartesian coordinates with a trust cap. Units eV, A."""
    x = x0.copy()
    mask = np.ones_like(x)
    if frozen:
        mask[frozen] = 0.0
    e, f = pot(x)
    f *= mask
    s_hist: list[np.ndarray] = []
    y_hist: list[np.ndarray] = []
    frames: list[Frame] = []
    for step in range(max_steps):
        fm = float(np.sqrt((f**2).sum(axis=1)).max())
        fr = Frame(step, x.copy(), pot.last.energy, pot.last_restraint_e, fm, pot.last.method)
        frames.append(fr)
        if callback:
            callback(fr)
        if fm < fmax:
            return x, frames, True
        g = -f.ravel()
        q = g.copy()
        alphas = []
        for s, y in reversed(list(zip(s_hist, y_hist))):
            rho = 1.0 / (y @ s)
            a = rho * (s @ q)
            alphas.append(a)
            q -= a * y
        if y_hist:
            gamma = (s_hist[-1] @ y_hist[-1]) / (y_hist[-1] @ y_hist[-1])
        else:
            gamma = 1.0 / 70.0  # ~ inverse of a typical stiffness in eV/A^2
        r = gamma * q
        for (s, y), a in zip(zip(s_hist, y_hist), reversed(alphas)):
            rho = 1.0 / (y @ s)
            b = rho * (y @ r)
            r += s * (a - b)
        p = -r.reshape(x.shape) * mask
        if (p.ravel() @ g) > 0:  # not a descent direction: reset
            s_hist.clear()
            y_hist.clear()
            p = f / 70.0
        longest = float(np.sqrt((p**2).sum(axis=1)).max())
        if longest > max_step:
            p *= max_step / longest
        x_new = x + p
        e_new, f_new = pot(x_new)
        f_new *= mask
        if e_new > e + 1e-4 and step > 0:
            # backtrack once, then reset memory
            p *= 0.5
            x_new = x + p
            e_new, f_new = pot(x_new)
            f_new *= mask
            s_hist.clear()
            y_hist.clear()
        s = (x_new - x).ravel()
        y = (f - f_new).ravel()
        if s @ y > 1e-10:
            s_hist.append(s)
            y_hist.append(y)
            if len(s_hist) > memory:
                s_hist.pop(0)
                y_hist.pop(0)
        x, e, f = x_new, e_new, f_new
    fm = float(np.sqrt((f**2).sum(axis=1)).max())
    frames.append(Frame(max_steps, x.copy(), pot.last.energy, pot.last_restraint_e, fm,
                        pot.last.method))
    return x, frames, False


def relax(
    mol: Molecule,
    restraints: list[Restraint] | None = None,
    *,
    method: str = "GFN1-xTB",
    solvent: str | None = None,
    fmax: float = 0.02,
    max_steps: int = 400,
    frozen: list[int] | None = None,
    callback=None,
) -> OptResult:
    t0 = time.time()
    pot = Potential(mol, restraints or [], method, solvent)
    x, frames, ok = fire_lbfgs(pot, mol.coords, fmax=fmax, max_steps=max_steps, frozen=frozen,
                               callback=callback)
    out = mol.copy()
    out.coords = x
    final = pot.calc.compute(x)
    return OptResult(out, frames, ok, pot.calls, time.time() - t0, final.method, final.energy,
                     final.bond_orders(0.1))


def quick_clean(
    mol: Molecule,
    user_restraints: list[Restraint] | None = None,
    *,
    k: float = 10.0,
    c: float | None = None,
    method: str = "GFN1-xTB",
    solvent: str | None = None,
    fmax: float = 0.03,
    max_steps: int = 300,
    callback=None,
) -> OptResult:
    """Partial bonds -> Pauling targets -> restrained GFN2 relaxation."""
    rs = partial_bond_restraints(mol, k=k, c=c) + list(user_restraints or [])
    res = relax(mol, rs, method=method, solvent=solvent, fmax=fmax, max_steps=max_steps,
                callback=callback)
    # keep the user's float orders for drawn partial bonds; refresh the rest from Wiberg
    new_bonds = dict(mol.bonds)
    res.mol.bonds = new_bonds
    res.note = f"{len(rs)} restraints ({sum(r.source == 'partial-bond' for r in rs)} from partial bonds)"
    return res


# -- Hessian, frequencies -----------------------------------------------------------


def hessian(mol: Molecule, *, method="GFN1-xTB", solvent=None, h: float = 0.005) -> np.ndarray:
    """Central-difference Hessian, eV/A^2, (3n,3n). 6n gradient calls; ms each in tblite."""
    calc = tb.calculator_for(mol, method, solvent)
    x0 = mol.coords.copy()
    n = mol.n
    H = np.zeros((3 * n, 3 * n))
    for a in range(n):
        for d in range(3):
            xp = x0.copy()
            xp[a, d] += h
            gp = -calc.compute(xp).forces_ev_per_a.ravel()
            xm = x0.copy()
            xm[a, d] -= h
            gm = -calc.compute(xm).forces_ev_per_a.ravel()
            H[3 * a + d] = (gp - gm) / (2 * h)
    calc.compute(x0)
    return 0.5 * (H + H.T)


def _project_tr(x: np.ndarray, masses: np.ndarray) -> np.ndarray:
    """Projector removing translations and rotations in mass-weighted coordinates."""
    n = len(masses)
    sm = np.sqrt(masses)
    com = (masses[:, None] * x).sum(0) / masses.sum()
    r = x - com
    vecs = []
    for d in range(3):
        v = np.zeros((n, 3))
        v[:, d] = sm
        vecs.append(v.ravel())
    for d in range(3):
        axis = np.zeros(3)
        axis[d] = 1
        v = np.cross(axis, r) * sm[:, None]
        vecs.append(v.ravel())
    B = np.array(vecs).T
    q, rr = np.linalg.qr(B)
    keep = np.abs(np.diag(rr)) > 1e-6
    q = q[:, keep]
    return np.eye(3 * n) - q @ q.T


@dataclass
class Frequencies:
    wavenumbers: np.ndarray  # cm^-1, imaginary as negative
    modes: np.ndarray  # (nmodes, n, 3) Cartesian displacement, normalised
    method: str

    @property
    def n_imaginary(self) -> int:
        return int((self.wavenumbers < -50).sum())

    def to_json(self, nmodes: int = 12) -> dict:
        return {
            "method": self.method,
            "wavenumbers": self.wavenumbers.round(1).tolist(),
            "n_imaginary": self.n_imaginary,
            "modes": self.modes[:nmodes].round(4).tolist(),
        }


def frequencies(mol: Molecule, *, method="GFN1-xTB", solvent=None, H=None) -> Frequencies:
    if H is None:
        H = hessian(mol, method=method, solvent=solvent)
    m = np.repeat([mass(int(z)) for z in mol.numbers], 3)
    Mi = 1 / np.sqrt(m)
    Hm = H * np.outer(Mi, Mi)
    P = _project_tr(mol.coords, np.array([mass(int(z)) for z in mol.numbers]))
    Hm = P @ Hm @ P
    w, v = np.linalg.eigh(Hm)
    # eV/A^2/amu -> cm^-1
    conv = math.sqrt(1.602176634e-19 / 1e-20 / 1.66053906660e-27) / (2 * math.pi * 2.99792458e10)
    nu = np.sign(w) * np.sqrt(np.abs(w)) * conv
    keep = np.abs(nu) > 1.0
    order = np.argsort(nu[keep])
    nu = nu[keep][order]
    vec = v[:, keep][:, order]
    modes = (vec * Mi[:, None]).T.reshape(-1, mol.n, 3)
    modes /= np.linalg.norm(modes.reshape(len(modes), -1), axis=1)[:, None, None]
    # drop the near-zero residual TR modes
    real = np.abs(nu) > 15
    return Frequencies(nu[real], modes[real], method)


# -- saddle refinement -----------------------------------------------------------------


def sella_ts(
    mol: Molecule,
    *,
    method: str = "GFN1-xTB",
    solvent: str | None = None,
    fmax: float = 0.01,
    steps: int = 300,
    callback=None,
    internal_first: bool = False,
    exact_hessian: bool = True,
) -> OptResult:
    """First-order saddle search with Sella on GFN2, unrestrained.

    Cartesian by default: Sella's internal-coordinate update fails on loosely bound bimolecular
    TSs ("Geometry update ODE is taking too long"), which is exactly our use case. The initial
    Hessian is the exact finite-difference GFN2 Hessian, cheap at tblite speed.
    """
    from ase import Atoms
    from ase.calculators.calculator import Calculator, all_changes
    from sella import Sella

    t0 = time.time()
    calc_tb = tb.calculator_for(mol, method, solvent)
    frames: list[Frame] = []

    class _C(Calculator):
        implemented_properties = ("energy", "forces")

        def calculate(self, atoms=None, properties=("energy",), system_changes=all_changes):
            super().calculate(atoms, properties, system_changes)
            r = calc_tb.compute(self.atoms.positions)
            self.results = {"energy": r.energy * HARTREE_TO_EV, "forces": r.forces_ev_per_a}

    def hess_fn(at):
        tmp = mol.copy()
        tmp.coords = at.positions.copy()
        return hessian(tmp, method=method, solvent=solvent)

    calls = 0
    converged = False
    note = ""
    for internal in (internal_first, not internal_first):
        atoms = Atoms(numbers=mol.numbers, positions=mol.coords)
        atoms.calc = _C()
        opt = Sella(atoms, internal=internal, logfile=None, trajectory=None,
                    hessian_function=hess_fn if exact_hessian else None)
        try:
            for step, _ in enumerate(opt.irun(fmax=fmax, steps=steps)):
                calls += 1
                f = atoms.get_forces()
                fm = float(np.sqrt((f**2).sum(1)).max())
                e = atoms.get_potential_energy() / HARTREE_TO_EV
                fr = Frame(step, atoms.positions.copy(), e, 0.0, fm, calc_tb.method)
                frames.append(fr)
                if callback:
                    callback(fr)
                if fm < fmax:
                    converged = True
            note = f"Sella saddle search, {'internal' if internal else 'Cartesian'} coordinates"
            break
        except RuntimeError as exc:
            note = f"Sella {'internal' if internal else 'Cartesian'} failed: {exc}; "
            continue
    out = mol.copy()
    out.coords = atoms.positions.copy()
    final = calc_tb.compute(out.coords)
    return OptResult(out, frames, converged, calls, time.time() - t0, final.method,
                     final.energy, final.bond_orders(0.1), note)


# -- scans --------------------------------------------------------------------------


def scan_orders(
    mol: Molecule,
    pairs: list[tuple[int, int]],
    orders: list[float],
    *,
    k: float = 10.0,
    method: str = "GFN1-xTB",
    solvent=None,
    user_restraints=None,
) -> Iterator[tuple[float, OptResult]]:
    """Relaxed scan along the bond order of the given pairs (all set together)."""
    cur = mol.copy()
    for o in orders:
        for i, j in pairs:
            cur.set_bond(i, j, o)
        rs = []
        for i, j in pairs:
            rs.append(Restraint("distance", (i, j),
                                pauling_distance(int(cur.numbers[i]), int(cur.numbers[j]), o),
                                k, "scan"))
        res = relax(cur, rs + list(user_restraints or []), method=method, solvent=solvent,
                    fmax=0.05, max_steps=200)
        res.mol.bonds = dict(cur.bonds)
        cur = res.mol.copy()
        yield o, res


def scan_distances(
    mol: Molecule,
    pairs: list[tuple[int, int]],
    distances: list[list[float]] | list[float],
    *,
    k: float = 20.0,
    method: str = "GFN1-xTB",
    solvent=None,
    user_restraints=None,
):
    cur = mol.copy()
    for row in distances:
        row = row if isinstance(row, (list, tuple)) else [row] * len(pairs)
        rs = [Restraint("distance", p, d, k, "scan") for p, d in zip(pairs, row)]
        res = relax(cur, rs + list(user_restraints or []), method=method, solvent=solvent,
                    fmax=0.05, max_steps=200)
        res.mol.bonds = dict(cur.bonds)
        cur = res.mol.copy()
        yield row, res


def ts_from_scan(
    mol: Molecule,
    pairs: list[tuple[int, int]],
    start: float,
    stop: float,
    n: int = 12,
    **kw,
) -> tuple[OptResult, list[tuple[float, float]]]:
    """Relaxed distance scan (all pairs together), pick the energy maximum, refine with Sella."""
    grid = list(np.linspace(start, stop, n))
    best = None
    profile = []
    for d, res in scan_distances(mol, pairs, grid, **{k: v for k, v in kw.items()
                                                       if k in ("method", "solvent", "k")}):
        profile.append((float(d[0] if isinstance(d, list) else d), res.energy_hartree))
        if best is None or res.energy_hartree > best.energy_hartree:
            best = res
    ts = sella_ts(best.mol, **{k: v for k, v in kw.items() if k in ("method", "solvent")})
    ts.mol.bonds = dict(mol.bonds)
    return ts, profile


def barrier_kcal(ts_energy: float, ref_energy: float) -> float:
    return (ts_energy - ref_energy) * HARTREE_TO_KCAL


__all__ = [
    "ANGSTROM_TO_BOHR",
    "Restraint",
    "dihedral",
    "frequencies",
    "hessian",
    "partial_bond_restraints",
    "pauling_distance",
    "pauling_order",
    "quick_clean",
    "relax",
    "scan_distances",
    "scan_orders",
    "sella_ts",
    "ts_from_scan",
]


def auto_ts(
    mol: Molecule,
    user_restraints: list[Restraint] | None = None,
    *,
    method: str = "GFN1-xTB",
    solvent: str | None = None,
    c: float | None = None,
    scan_from: float = 0.5,
    scan_to: float = -0.6,
    n_scan: int = 12,
    callback=None,
    log: list[str] | None = None,
) -> OptResult:
    """Partial bonds in, saddle point out.

    1. assemble fragments joined only by partial bonds (face-on approach),
    2. quick_clean (Pauling targets + restrained GFN2),
    3. relaxed scan of all partial bonds together, as offsets from the cleaned distances,
    4. Sella from the scan maximum (Cartesian, exact initial Hessian).
    """
    from labile.assemble import assemble

    log = log if log is not None else []
    partial = [(i, j) for (i, j), o in mol.bonds.items() if 0 < o < PARTIAL_HI]
    if not partial:
        raise ValueError("no partial bonds: mark the forming/breaking bonds first")
    targets = {
        (i, j): pauling_distance(int(mol.numbers[i]), int(mol.numbers[j]), mol.bonds[(i, j)], c)
        for i, j in partial
    }
    a, alog = assemble(mol, targets)
    log += alog
    cl = quick_clean(a, user_restraints, c=c, method=method, solvent=solvent, callback=callback)
    log.append(f"quick clean: {cl.calls} gradient calls, {cl.seconds:.2f} s, {cl.note}")
    d0 = [float(np.linalg.norm(cl.mol.coords[i] - cl.mol.coords[j])) for i, j in partial]
    rows = [[d + s for d in d0] for s in np.linspace(scan_from, scan_to, n_scan)]
    best = None
    profile = []
    frames = []
    for row, res in scan_distances(cl.mol, partial, rows, method=method, solvent=solvent,
                                   user_restraints=[r for r in (user_restraints or [])
                                                    if r.kind != "distance"]):
        profile.append((row, res.energy_hartree))
        frames.append(np.round(res.mol.coords, 4).tolist())
        if callback and res.frames:
            callback(res.frames[-1])
        if best is None or res.energy_hartree > best.energy_hartree:
            best = res
    log.append("scan maximum at " + ", ".join(
        f"{i}-{j} {np.linalg.norm(best.mol.coords[i] - best.mol.coords[j]):.2f}" for i, j in partial))
    ts = sella_ts(best.mol, method=method, solvent=solvent, callback=callback)
    log.append(f"Sella: converged={ts.converged}, {ts.calls} steps, {ts.seconds:.2f} s; {ts.note}")
    ts.mol.bonds = dict(mol.bonds)
    ts.note = "; ".join(log)
    ts.profile = [  # type: ignore[attr-defined]
        {"distances": [round(v, 3) for v in row], "energy_hartree": e, "coords": c}
        for (row, e), c in zip(profile, frames)
    ]
    return ts


def irc_lite(
    ts: Molecule,
    *,
    method: str = "GFN1-xTB",
    solvent: str | None = None,
    step: float = 0.15,
    max_steps: int = 300,
    every: int = 2,
    mode: np.ndarray | None = None,
) -> dict:
    """Downhill paths from a TS along both directions of the imaginary mode.

    NOT an IRC: it is a displacement along the transition vector followed by a trust-capped
    L-BFGS descent in Cartesian coordinates (no mass weighting), which is monotone in energy but
    not a minimum-energy path. It gives the two minima the saddle
    connects and a smooth-enough path to animate orbitals along. Use a real IRC for anything
    quantitative.
    """
    if mode is None:
        f = frequencies(ts, method=method, solvent=solvent)
        if not len(f.wavenumbers) or f.wavenumbers[0] > -50:
            raise ValueError("structure has no imaginary mode: not a TS")
        mode = f.modes[0]
    mode = np.asarray(mode) / np.linalg.norm(mode)
    calc = tb.calculator_for(ts, method, solvent)
    out = {}
    for sign, name in ((-1, "backward"), (1, "forward")):
        x0 = ts.coords + sign * step * mode / np.abs(mode).max()
        pot = Potential(Molecule(ts.numbers, x0, dict(ts.bonds), ts.charge, ts.mult), [],
                        method, solvent)
        frames = []
        x, fr, _ = fire_lbfgs(pot, x0, fmax=0.02, max_steps=max_steps, max_step=0.08)
        for f_ in fr[::every]:
            frames.append((f_.coords, f_.energy_hartree))
        frames.append((x, calc.compute(x).energy))
        out[name] = frames
    e_ts = calc.compute(ts.coords).energy
    path = list(reversed(out["backward"])) + [(ts.coords.copy(), e_ts)] + out["forward"]
    return {
        "method": method + (f"/ALPB({solvent})" if solvent else ""),
        "frames": [np.round(c, 4).tolist() for c, _ in path],
        "energies_hartree": [float(e) for _, e in path],
        "ts_index": len(out["backward"]),
        "note": "IRC-lite: steepest descent from the TS along the imaginary mode, not a true IRC",
    }


def _stretch_vectors(x: np.ndarray, pairs) -> list[np.ndarray]:
    out = []
    for i, j in pairs:
        u = x[i] - x[j]
        u = u / np.linalg.norm(u)
        v = np.zeros_like(x)
        v[i] = u
        v[j] = -u
        out.append(v.ravel() / np.sqrt(2))
    return out


def guide_coefficients(mol: Molecule, pairs, H=None, method="GFN1-xTB", solvent=None):
    """Relative signs/weights of the partial-bond stretches along the softest combined mode."""
    if H is None:
        H = hessian(mol, method=method, solvent=solvent)
    S = np.array(_stretch_vectors(mol.coords, pairs)).T
    hk = S.T @ H @ S
    _w, v = np.linalg.eigh(hk)
    c = v[:, 0]
    if c[np.argmax(np.abs(c))] < 0:
        c = -c
    return c / np.abs(c).max(), H


def prfo_ts(
    mol: Molecule,
    guide_pairs: list[tuple[int, int]],
    *,
    method: str = "GFN1-xTB",
    solvent: str | None = None,
    fmax: float = 0.02,
    max_steps: int = 150,
    trust: float = 0.1,
    rehess_every: int = 8,
    guide_curvature: float = 1.0,
    callback=None,
) -> OptResult:
    """Mode-following partitioned rational-function optimisation (Baker 1986), Cartesian.

    The followed mode is chosen, at the start, as the Hessian eigenvector with the largest summed
    |overlap| with the stretches of the partial bonds (the bonds the user drew), and afterwards
    as the eigenvector most similar to the previously followed one. This is what makes the search
    land on *the drawn reaction's* saddle rather than whichever saddle is nearest: it uses the
    bond orders as the reaction coordinate. Exact finite-difference Hessian every
    `rehess_every` steps, Bofill updates in between.
    """
    t0 = time.time()
    calc = tb.calculator_for(mol, method, solvent)
    x = mol.coords.copy()
    masses = np.array([mass(int(z)) for z in mol.numbers])
    frames: list[Frame] = []
    calls = 0

    def grad(xx):
        nonlocal calls
        calls += 1
        r = calc.compute(xx)
        return r.energy, -r.forces_ev_per_a.ravel()

    def full_hessian(xx):
        nonlocal calls
        tmp = mol.copy()
        tmp.coords = xx.copy()
        calls += 6 * mol.n
        return hessian(tmp, method=method, solvent=solvent)

    e, g = grad(x)
    H = full_hessian(x)
    # Guide: the combination of partial-bond stretches with the lowest curvature (this picks the
    # relative signs, e.g. one bond forming while another breaks). Give it negative curvature in
    # the starting Hessian so the lowest mode IS the drawn reaction coordinate.
    S = np.array(_stretch_vectors(x, guide_pairs)).T  # (3n, k)
    Q, _ = np.linalg.qr(S)
    hk = Q.T @ H @ Q
    _wk, vk_ = np.linalg.eigh(hk)
    guide = Q @ vk_[:, 0]
    guide /= np.linalg.norm(guide)
    curv = float(guide @ H @ guide)
    H = H + (-abs(guide_curvature) - curv) * np.outer(guide, guide)
    followed = guide.copy()
    note = f"guide curvature {curv:+.2f} -> {-abs(guide_curvature):+.2f} eV/A^2"
    converged = False
    for step in range(max_steps):
        # project translations/rotations (unweighted projector)
        P = _project_tr(x, np.ones(len(masses)))
        Hp = P @ H @ P
        gp = P @ g
        w, V = np.linalg.eigh(Hp)
        keep = np.abs(w) > 1e-5
        # TR modes have ~0 eigenvalues after projection; drop them
        w, V = w[keep], V[:, keep]
        fm = float(np.sqrt((g.reshape(-1, 3) ** 2).sum(1)).max())
        fr = Frame(step, x.copy(), e / HARTREE_TO_EV, 0.0, fm, calc.method)
        frames.append(fr)
        if callback:
            callback(fr)
        if fm < fmax and w[0] < 0:
            converged = True
            break
        ov = np.abs(V.T @ followed)
        k = int(np.argmax(ov))
        vk = V[:, k]
        followed = vk.copy()
        F = V.T @ gp
        # maximise along k
        lp = 0.5 * w[k] + 0.5 * np.sqrt(w[k] ** 2 + 4 * F[k] ** 2)
        dx = -F[k] / (w[k] - lp) * vk
        # minimise along the rest: lowest root of lambda = sum F_i^2 / (lambda - b_i)
        others = [i for i in range(len(w)) if i != k]
        bo = w[others]
        Fo = F[others]
        lo_b = float(bo.min())
        hi = min(lo_b, 0.0) - 1e-8
        lo = hi - 1e3
        for _ in range(200):  # bisection on f(l) = l - sum F^2/(l - b)
            mid = 0.5 * (lo + hi)
            fmid = mid - float((Fo**2 / (mid - bo)).sum())
            if fmid > 0:
                hi = mid
            else:
                lo = mid
        ln = 0.5 * (lo + hi)
        dx += -(V[:, others] @ (Fo / (bo - ln)))
        dx = dx.reshape(-1, 3)
        longest = float(np.sqrt((dx**2).sum(1)).max())
        if longest > trust:
            dx *= trust / longest
        x_new = x + dx
        e_new, g_new = grad(x_new)
        s = (x_new - x).ravel()
        if (step + 1) % rehess_every == 0:
            H = full_hessian(x_new)
        else:
            # Bofill update
            y = g_new - g
            xi = y - H @ s
            ss = s @ s
            if ss > 1e-12:
                ms = (xi @ s)
                d_sr1 = np.outer(xi, xi) / ms if abs(ms) > 1e-10 else 0.0
                d_psb = (np.outer(xi, s) + np.outer(s, xi)) / ss - (ms) * np.outer(s, s) / ss**2
                phi = ms**2 / ((xi @ xi) * ss) if (xi @ xi) > 1e-14 else 1.0
                H = H + phi * d_sr1 + (1 - phi) * d_psb if abs(ms) > 1e-10 else H + d_psb
        x, e, g = x_new, e_new, g_new
    out = mol.copy()
    out.coords = x
    final = calc.compute(x)
    return OptResult(out, frames, converged, calls, time.time() - t0, final.method, final.energy,
                     final.bond_orders(0.1), "P-RFO mode following; " + note)


def guided_ts(
    mol: Molecule,
    user_restraints: list[Restraint] | None = None,
    *,
    method: str = "GFN1-xTB",
    solvent: str | None = None,
    c: float | None = None,
    callback=None,
    log: list[str] | None = None,
    fallback_scan: bool = True,
    n_conformers: int = 12,
    n_clean: int = 3,
) -> OptResult:
    """Partial bonds in, saddle out, without a scan: assemble, quick clean, P-RFO following the
    mode that stretches the drawn partial bonds. Falls back to `auto_ts` (scan + Sella) if P-RFO
    does not converge to exactly one imaginary mode."""
    from labile.assemble import assemble

    log = log if log is not None else []
    partial = [(i, j) for (i, j), o in mol.bonds.items() if 0 < o < PARTIAL_HI]
    if not partial:
        raise ValueError("no partial bonds: mark the forming/breaking bonds first")
    targets = {(i, j): pauling_distance(int(mol.numbers[i]), int(mol.numbers[j]), mol.bonds[(i, j)], c)
               for i, j in partial}
    # candidates: the user's own geometry (assembled) plus distance-bounds conformers
    from labile.embed import ts_conformers

    a, alog = assemble(mol, targets)
    log += alog
    cands = [("drawn", a.coords)]
    try:
        for k, xyz in enumerate(ts_conformers(mol, targets, n=n_conformers)):
            cands.append((f"embed{k}", xyz))
    except Exception as exc:  # noqa: BLE001
        log.append(f"bounds embedding failed: {exc}")
    rs = partial_bond_restraints(mol, k=10.0, c=c) + list(user_restraints or [])
    pot_calc = tb.calculator_for(mol, method, solvent)
    scored = []
    for name, xyz in cands:
        try:
            e = pot_calc.compute(xyz).energy * HARTREE_TO_EV + restraint_energy_forces(rs, xyz)[0]
            scored.append((e, name, xyz))
        except Exception:  # noqa: BLE001, S112 - an embedder failure just drops that candidate
            continue
    scored.sort(key=lambda t: t[0])
    best = None
    for e0, name, xyz in scored[:max(1, n_clean)]:
        trial = mol.copy()
        trial.coords = np.array(xyz)
        res = quick_clean(trial, user_restraints, c=c, method=method, solvent=solvent,
                          callback=callback)
        score = res.energy_hartree * HARTREE_TO_EV + restraint_energy_forces(rs, res.mol.coords)[0]
        if best is None or score < best[0]:
            best = (score, name, res)
    cl = best[2]
    log.append(f"{len(cands)} candidate geometries ({len(cands) - 1} bounds-embedded), cleaned "
               f"{min(len(scored), n_clean)}, kept '{best[1]}'")
    # bracket the maximum along the sign-aware combination of partial-bond stretches
    coef, _ = guide_coefficients(cl.mol, partial, method=method, solvent=solvent)
    d0 = np.array([np.linalg.norm(cl.mol.coords[i] - cl.mol.coords[j]) for i, j in partial])
    best = None
    prof = []
    start_geom = cl.mol
    for t in np.linspace(-0.3, 0.9, 9):
        row = list(np.maximum(d0 + t * coef, 0.9))
        res = relax(start_geom, [Restraint("distance", p, d, 20.0, "scan") for p, d in zip(partial, row)]
                    + [r for r in (user_restraints or []) if r.kind != "distance"],
                    method=method, solvent=solvent, fmax=0.05, max_steps=150)
        start_geom = res.mol
        prof.append((float(t), res.energy_hartree))
        if callback and res.frames:
            callback(res.frames[-1])
        if best is None or res.energy_hartree > best.energy_hartree:
            best = res
    log.append("guide " + ", ".join(f"{i}-{j}:{c:+.2f}" for (i, j), c in zip(partial, coef))
               + f"; bracket max at t={max(prof, key=lambda q: q[1])[0]:+.2f} A")
    ts = prfo_ts(best.mol, partial, method=method, solvent=solvent, callback=callback)
    f = frequencies(ts.mol, method=method, solvent=solvent)
    log.append(f"P-RFO: converged={ts.converged}, {len(ts.frames)} steps, {ts.calls} gradient calls, "
               f"{ts.seconds:.1f} s, {f.n_imaginary} imaginary; {ts.note}")
    if (not ts.converged or f.n_imaginary != 1) and fallback_scan:
        log.append("falling back to scan + Sella")
        ts2 = auto_ts(mol, user_restraints, method=method, solvent=solvent, c=c, callback=callback,
                      log=log)
        f2 = frequencies(ts2.mol, method=method, solvent=solvent)
        if f2.n_imaginary == 1 or f.n_imaginary != 1:
            ts = ts2
    ts.mol.bonds = dict(mol.bonds)
    ts.note = "; ".join(log)
    return ts
