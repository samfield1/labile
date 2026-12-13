"""In-process GFN-xTB through tblite. The real-time tier.

The xtb subprocess costs ~0.5 s of process start and file I/O before it computes anything. tblite
runs the same Hamiltonian in-process: about a millisecond for ethylene and tens of milliseconds
for a 40-atom transition state, single threaded. That is what makes "drag a bond, watch the
orbitals move" possible.

Threading: tblite's OpenMP pool costs seconds to spin up on WSL and buys nothing for molecules
this size, so OMP_NUM_THREADS is pinned to 1 here unless the caller set it.

Method label for every number out of this module: the `method` field ("GFN1-xTB" by default).
"""

from __future__ import annotations

import os

os.environ.setdefault("OMP_NUM_THREADS", "1")

import threading
from dataclasses import dataclass

import numpy as np
from tblite.interface import Calculator

from lobile import basis
from lobile.elements import ANGSTROM_TO_BOHR, BOHR_TO_ANGSTROM
from lobile.molecule import Molecule

_LOCK = threading.Lock()


@dataclass(slots=True)
class TBResult:
    method: str
    energy: float  # Hartree
    gradient: np.ndarray  # (n,3) Hartree/Bohr
    charges: np.ndarray  # (n,)
    wbo: np.ndarray  # (n,n) Wiberg/Mayer bond orders
    orbital_energies: np.ndarray  # (nmo,) Hartree
    occupations: np.ndarray  # (nmo,)
    coefficients: np.ndarray  # (nao, nmo), tblite AO order (s; p: y z x; d: m=-2..2)
    dipole: np.ndarray  # (3,) e*Bohr
    raw: object = None  # tblite Result, for warm restarts

    @property
    def homo(self) -> int:
        occ = np.where(self.occupations > 0.5)[0]
        return int(occ.max()) if occ.size else -1

    @property
    def lumo(self) -> int:
        return self.homo + 1

    @property
    def forces_ev_per_a(self) -> np.ndarray:
        return -self.gradient * 27.211386245988 / BOHR_TO_ANGSTROM

    def bond_orders(self, floor: float = 0.05) -> dict[tuple[int, int], float]:
        n = self.wbo.shape[0]
        out = {}
        for i in range(n):
            for j in range(i + 1, n):
                if self.wbo[i, j] >= floor:
                    out[(i, j)] = float(self.wbo[i, j])
        return out

    def summary(self) -> dict:
        h = self.homo
        return {
            "method": self.method,
            "energy_hartree": float(self.energy),
            "homo": h,
            "gap_ev": float((self.orbital_energies[h + 1] - self.orbital_energies[h]) * 27.211386245988)
            if 0 <= h < len(self.orbital_energies) - 1
            else None,
            "orbital_energies_ev": (self.orbital_energies * 27.211386245988).round(4).tolist(),
            "occupations": self.occupations.round(3).tolist(),
            "charges": self.charges.round(4).tolist(),
            "dipole_debye": float(np.linalg.norm(self.dipole) * 2.541746),
        }


class TB:
    """A reusable calculator bound to one composition. Warm-starts from the previous result."""

    def __init__(
        self,
        numbers,
        *,
        charge: int = 0,
        uhf: int = 0,
        method: str = "GFN1-xTB",
        solvent: str | None = None,
        accuracy: float = 1.0,
        etemp: float = 300.0,
    ):
        self.numbers = np.asarray(numbers, dtype=int)
        self.charge = int(charge)
        self.uhf = int(uhf)
        self.method = method
        self.solvent = solvent
        self.accuracy = accuracy
        self.etemp = etemp
        self._calc: Calculator | None = None
        self._last = None
        self._last_coords: np.ndarray | None = None

    def _make(self, coords_bohr: np.ndarray) -> Calculator:
        calc = Calculator(
            self.method, self.numbers, coords_bohr, charge=float(self.charge), uhf=self.uhf
        )
        calc.set("verbosity", 0)
        calc.set("accuracy", self.accuracy)
        if self.solvent:
            calc.add("alpb-solvation", self.solvent)
        return calc

    def _fresh(self, xyz: np.ndarray):
        self._calc = self._make(xyz)
        try:
            return self._calc.singlepoint()
        except RuntimeError:
            # strained, half-bonded geometries: more cycles and Fermi smearing (kT = 0.005 Eh,
            # ~1600 K) converge where the default fails. That energy carries a small smearing
            # term; the calculator is rebuilt cold so the next call is unsmeared.
            hot = self._make(xyz)
            hot.set("max-iter", 1000)
            hot.set("temperature", 0.005)
            return hot.singlepoint()

    def compute(self, coords_ang: np.ndarray) -> TBResult:
        basis.use(self.method)  # coefficients and the real-space basis must come from one method
        xyz = np.asarray(coords_ang, dtype=float).reshape(-1, 3) * ANGSTROM_TO_BOHR
        with _LOCK:
            if self._calc is None:
                res = self._fresh(xyz)
            else:
                self._calc.update(xyz)
                # Warm start only for small moves: a big jump can land SCF in the wrong state.
                big = self._last_coords is None or np.abs(xyz - self._last_coords).max() > 0.5
                try:
                    res = self._calc.singlepoint() if big else self._calc.singlepoint(self._last)
                except RuntimeError:
                    res = self._fresh(xyz)
            self._last = res
            self._last_coords = xyz.copy()
            return TBResult(
                method=self.method + (f"/ALPB({self.solvent})" if self.solvent else ""),
                energy=float(res.get("energy")),
                gradient=np.array(res.get("gradient")),
                charges=np.array(res.get("charges")),
                wbo=_wbo(res.get("bond-orders")),
                orbital_energies=np.array(res.get("orbital-energies")).ravel(),
                occupations=np.array(res.get("orbital-occupations")).ravel(),
                coefficients=np.array(res.get("orbital-coefficients")).reshape(
                    -1, np.array(res.get("orbital-energies")).size
                ),
                dipole=np.array(res.get("dipole")),
                raw=res,
            )


def _wbo(raw) -> np.ndarray:
    a = np.array(raw)
    if a.ndim == 3:
        # tblite reports open-shell orders with shape (n, n, 2), but the buffer is laid out
        # (2, n, n) in C order. Summing the last axis gives an asymmetric matrix with a
        # non-zero diagonal; reshape first, then the spin sum is the total Wiberg order.
        n = a.shape[0]
        a = a.reshape(-1).reshape(a.shape[-1], n, n).sum(axis=0)
    return a


_CACHE: dict[tuple, TB] = {}


def calculator_for(mol: Molecule, method: str = "GFN1-xTB", solvent: str | None = None) -> TB:
    key = (tuple(mol.numbers.tolist()), mol.charge, mol.uhf, method, solvent)
    tb = _CACHE.get(key)
    if tb is None:
        if len(_CACHE) > 32:
            _CACHE.clear()
        tb = TB(mol.numbers, charge=mol.charge, uhf=mol.uhf, method=method, solvent=solvent)
        _CACHE[key] = tb
    return tb


def singlepoint(mol: Molecule, method: str = "GFN1-xTB", solvent: str | None = None) -> TBResult:
    return calculator_for(mol, method, solvent).compute(mol.coords)
