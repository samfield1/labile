"""Partial bonds as a first class feature.

The usual stack throws this information away. RDKit gives you single, double, triple, aromatic.
A transition state has none of those: it has a bond at 0.42 and another at 0.61, and that pair is
the entire story of the step. So the primitive here is a float, and an integer bond order is
treated as the special case, not the other way round.

Bond orders come from xtb's Wiberg/Mayer analysis (the `.wbo` file). They are basis dependent and
method dependent, so a number here is only comparable against another number computed the same
way. Never compare a GFN2 bond order against a DFT one and call the difference physical.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

#: Below this, two atoms are not considered connected at all. Chosen to sit under the weakest
#: thing anyone calls a bond and above the numerical noise of a converged GFN2 calculation.
NOISE_FLOOR = 0.05

#: A bond order inside this window is "partial": neither clearly present nor clearly absent.
#: These are the bonds a transition state is made of, and the ones a viewer must draw differently.
PARTIAL_LO = 0.15
PARTIAL_HI = 0.85


@dataclass(frozen=True, slots=True)
class Bond:
    """One atom pair with a continuous order."""

    i: int
    j: int
    order: float

    @property
    def is_partial(self) -> bool:
        return PARTIAL_LO <= self.order <= PARTIAL_HI

    @property
    def nearest_integer(self) -> int:
        return round(self.order)

    @property
    def deviation(self) -> float:
        """How far this bond is from any integer. The quantity Lewis structures discard."""
        return abs(self.order - self.nearest_integer)

    def classify(self) -> str:
        if self.order < NOISE_FLOOR:
            return "none"
        if self.is_partial:
            return "partial"
        return {1: "single", 2: "double", 3: "triple"}.get(self.nearest_integer, "higher")

    def __str__(self) -> str:
        return f"{self.i:>3}-{self.j:<3} {self.order:5.2f}  {self.classify()}"


@dataclass(slots=True)
class BondTable:
    """Every pair above the noise floor, for one geometry."""

    bonds: list[Bond] = field(default_factory=list)

    @classmethod
    def from_wbo(cls, path: str | Path, floor: float = NOISE_FLOOR) -> BondTable:
        """Parse an xtb `.wbo` file: one `i j order` triple per line, 1-indexed atoms."""
        bonds: list[Bond] = []
        for line in Path(path).read_text().splitlines():
            parts = line.split()
            if len(parts) != 3:
                continue
            i, j, order = int(parts[0]), int(parts[1]), float(parts[2])
            if order >= floor:
                bonds.append(Bond(i, j, order))
        return cls(sorted(bonds, key=lambda b: (b.i, b.j)))

    def partial(self) -> list[Bond]:
        """The bonds that make this geometry interesting."""
        return [b for b in self.bonds if b.is_partial]

    def get(self, i: int, j: int) -> float:
        """Order for one pair, 0.0 when they are not bonded. Order of i and j does not matter."""
        a, b = (i, j) if i < j else (j, i)
        for bond in self.bonds:
            if (bond.i, bond.j) == (a, b):
                return bond.order
        return 0.0

    def changing(self, other: BondTable, threshold: float = 0.1) -> list[tuple[int, int, float]]:
        """Pairs whose order moved between two geometries, largest change first.

        This is the reaction coordinate, read off the electrons rather than assumed from the
        atom motion. Returns (i, j, delta) with delta positive for bonds being formed.
        """
        pairs = {(b.i, b.j) for b in self.bonds} | {(b.i, b.j) for b in other.bonds}
        moved = [
            (i, j, other.get(i, j) - self.get(i, j))
            for i, j in sorted(pairs)
            if abs(other.get(i, j) - self.get(i, j)) >= threshold
        ]
        return sorted(moved, key=lambda t: -abs(t[2]))

    def __len__(self) -> int:
        return len(self.bonds)

    def __iter__(self):
        return iter(self.bonds)
