"""Frontier orbitals, and keeping their identity straight across frames.

Two things make a naive orbital movie useless, and both are handled here.

**Phase.** The sign of an MO is arbitrary. Between two frames an eigensolver can hand back the
same orbital with every coefficient negated, and a viewer that trusts the sign will show the
lobes flipping colour for no physical reason. Fix the phase against the previous frame.

**Ordering.** "HOMO" is an index into a sorted list of eigenvalues, and near an avoided crossing
that index changes hands while the orbitals themselves vary smoothly. Following index n through a
reaction path follows a different orbital after the crossing. Follow maximum overlap instead.

Reading the coefficients: xtb writes a Molden file with `--molden`. The parser here reads the
`[MO]` section only, which is enough to track and to compare, but not enough to render a lobe in
space. Rendering needs the `[GTO]` basis and a grid, which belongs in the viewer.
"""

from __future__ import annotations

import itertools
from dataclasses import dataclass
from pathlib import Path

import numpy as np

HARTREE_TO_EV = 27.211386245988


@dataclass(slots=True)
class MolecularOrbital:
    index: int
    energy_hartree: float
    occupancy: float
    coefficients: np.ndarray
    spin: str = "Alpha"

    @property
    def energy_ev(self) -> float:
        return self.energy_hartree * HARTREE_TO_EV

    @property
    def is_occupied(self) -> bool:
        return self.occupancy > 0.5


@dataclass(slots=True)
class OrbitalSet:
    """Every MO from one calculation, in eigenvalue order."""

    orbitals: list[MolecularOrbital]

    @classmethod
    def from_molden(cls, path: str | Path) -> OrbitalSet:
        text = Path(path).read_text(errors="replace")
        lower = text.lower()
        start = lower.find("[mo]")
        if start < 0:
            raise ValueError(f"no [MO] section in {path}")
        body = text[start + 4 :]
        # The next bracketed section, if any, ends the MO block.
        end = body.find("\n[")
        if end >= 0:
            body = body[:end]

        orbitals: list[MolecularOrbital] = []
        energy = occ = None
        spin = "Alpha"
        coeffs: list[float] = []

        def flush() -> None:
            if energy is not None and coeffs:
                orbitals.append(
                    MolecularOrbital(
                        index=len(orbitals),
                        energy_hartree=energy,
                        occupancy=occ if occ is not None else 0.0,
                        coefficients=np.asarray(coeffs, dtype=float),
                        spin=spin,
                    )
                )

        for raw in body.splitlines():
            line = raw.strip()
            if not line:
                continue
            key = line.split("=")[0].strip().lower()
            if key in ("sym", "ene", "spin", "occup"):
                if key == "sym":
                    flush()
                    energy = occ = None
                    coeffs = []
                value = line.split("=", 1)[1].strip()
                if key == "ene":
                    energy = float(value)
                elif key == "occup":
                    occ = float(value)
                elif key == "spin":
                    spin = value
                continue
            parts = line.split()
            if len(parts) == 2:
                try:
                    coeffs.append(float(parts[1].replace("D", "E")))
                except ValueError:
                    continue
        flush()

        if not orbitals:
            raise ValueError(f"[MO] section in {path} parsed to zero orbitals")
        return cls(orbitals)

    # -- frontier ---------------------------------------------------------------

    @property
    def homo_index(self) -> int:
        occupied = [o.index for o in self.orbitals if o.is_occupied]
        if not occupied:
            raise ValueError("no occupied orbitals")
        return max(occupied)

    @property
    def lumo_index(self) -> int:
        virtual = [o.index for o in self.orbitals if not o.is_occupied]
        if not virtual:
            raise ValueError("no virtual orbitals; the basis is saturated with electrons")
        return min(virtual)

    def frontier(self, depth: int = 2) -> dict[str, MolecularOrbital]:
        """HOMO, HOMO-1 ... and LUMO, LUMO+1 ...

        Depth 2 is the default because regiochemical arguments usually need the second orbital:
        when HOMO and HOMO-1 are within a few kcal/mol, the one that reacts is whichever has
        amplitude on the right atom, not the higher one.
        """
        out: dict[str, MolecularOrbital] = {}
        h, lu = self.homo_index, self.lumo_index
        for k in range(depth):
            if h - k >= 0:
                out["HOMO" if k == 0 else f"HOMO-{k}"] = self.orbitals[h - k]
            if lu + k < len(self.orbitals):
                out["LUMO" if k == 0 else f"LUMO+{k}"] = self.orbitals[lu + k]
        return out

    @property
    def gap_ev(self) -> float:
        return (
            self.orbitals[self.lumo_index].energy_hartree
            - self.orbitals[self.homo_index].energy_hartree
        ) * HARTREE_TO_EV

    def __len__(self) -> int:
        return len(self.orbitals)


# -- tracking across frames -----------------------------------------------------


def overlap_matrix(a: OrbitalSet, b: OrbitalSet) -> np.ndarray:
    """|<a_i | b_j>| in coefficient space.

    PROXY, and the limitation is worth knowing before you trust a movie made from it. The true
    quantity is c_i^T S c_j with S the AO overlap matrix between the two geometries. This uses
    the identity for S, which is exact only if the basis functions did not move. Along a reaction
    path they do move, so the proxy degrades as the step size grows. It is good enough to catch a
    crossing between adjacent IRC frames and not good enough to publish.

    Doing it properly needs the `[GTO]` block from the Molden file and a two-centre overlap
    integral over contracted Gaussians.
    """
    ca = np.array([o.coefficients for o in a.orbitals])
    cb = np.array([o.coefficients for o in b.orbitals])
    n = min(ca.shape[1], cb.shape[1])
    ca, cb = ca[:, :n], cb[:, :n]
    # MOs are unit-normalised in the S metric, so identical orbitals do not have unit dot product
    # under the identity. Normalise to make the proxy a cosine (1 for an unchanged orbital).
    ca = ca / np.linalg.norm(ca, axis=1, keepdims=True)
    cb = cb / np.linalg.norm(cb, axis=1, keepdims=True)
    return np.abs(ca @ cb.T)


def track(a: OrbitalSet, b: OrbitalSet, index: int) -> tuple[int, float]:
    """Which orbital in `b` is the same orbital as `a[index]`.

    Returns the matched index and its overlap. An overlap well below 1 means the match is not
    trustworthy: either the step was too large or the orbital genuinely mixed, and in both cases
    the viewer should say so rather than draw a confident line.
    """
    row = overlap_matrix(a, b)[index]
    j = int(np.argmax(row))
    return j, float(row[j])


def phase_align(reference: MolecularOrbital, target: MolecularOrbital) -> MolecularOrbital:
    """Flip `target` so its sign convention matches `reference`. Purely cosmetic, and required."""
    n = min(reference.coefficients.size, target.coefficients.size)
    if float(reference.coefficients[:n] @ target.coefficients[:n]) >= 0:
        return target
    return MolecularOrbital(
        index=target.index,
        energy_hartree=target.energy_hartree,
        occupancy=target.occupancy,
        coefficients=-target.coefficients,
        spin=target.spin,
    )


def follow(sets: list[OrbitalSet], start_index: int) -> list[tuple[int, float]]:
    """Follow one orbital through a sequence of frames by maximum overlap.

    Returns (index, overlap) per frame. The first entry is always (start_index, 1.0). A dip in
    the overlap column is where the state changed character, which is usually the interesting
    frame rather than an error.
    """
    if not sets:
        return []
    path = [(start_index, 1.0)]
    current = start_index
    for prev, nxt in itertools.pairwise(sets):
        current, score = track(prev, nxt, current)
        path.append((current, score))
    return path
