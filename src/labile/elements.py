"""Element data: symbols, covalent radii, colours.

Covalent radii are Pyykko and Atsumi's single-bond set (Chem. Eur. J. 2009, 15, 186), which is
what the Pauling bond order to distance relation in `tsclean` is anchored on. Elements past the
table fall back to RDKit's periodic table.
"""

from __future__ import annotations

from rdkit import Chem

_PT = Chem.GetPeriodicTable()

SYMBOLS = [
    "X", "H", "He", "Li", "Be", "B", "C", "N", "O", "F", "Ne", "Na", "Mg", "Al", "Si", "P", "S",
    "Cl", "Ar", "K", "Ca", "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn", "Ga", "Ge",
    "As", "Se", "Br", "Kr", "Rb", "Sr", "Y", "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd",
    "In", "Sn", "Sb", "Te", "I", "Xe", "Cs", "Ba", "La", "Ce", "Pr", "Nd", "Pm", "Sm", "Eu", "Gd",
    "Tb", "Dy", "Ho", "Er", "Tm", "Yb", "Lu", "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg",
    "Tl", "Pb", "Bi", "Po", "At", "Rn",
]
Z_OF = {s: z for z, s in enumerate(SYMBOLS)}

#: Pyykko-Atsumi single-bond covalent radii, Angstrom.
COVALENT_RADIUS = {
    1: 0.32, 2: 0.46, 3: 1.33, 4: 1.02, 5: 0.85, 6: 0.75, 7: 0.71, 8: 0.63, 9: 0.64, 10: 0.67,
    11: 1.55, 12: 1.39, 13: 1.26, 14: 1.16, 15: 1.11, 16: 1.03, 17: 0.99, 18: 0.96, 19: 1.96,
    20: 1.71, 21: 1.48, 22: 1.36, 23: 1.34, 24: 1.22, 25: 1.19, 26: 1.16, 27: 1.11, 28: 1.10,
    29: 1.12, 30: 1.18, 31: 1.24, 32: 1.21, 33: 1.21, 34: 1.16, 35: 1.14, 36: 1.17, 37: 2.10,
    38: 1.85, 39: 1.63, 40: 1.54, 41: 1.47, 42: 1.38, 43: 1.28, 44: 1.25, 45: 1.25, 46: 1.20,
    47: 1.28, 48: 1.36, 49: 1.42, 50: 1.40, 51: 1.40, 52: 1.36, 53: 1.33, 54: 1.31, 77: 1.22,
    78: 1.23, 79: 1.24, 80: 1.33,
}

ANGSTROM_TO_BOHR = 1.0 / 0.52917721092
BOHR_TO_ANGSTROM = 0.52917721092
HARTREE_TO_KCAL = 627.5094740631
HARTREE_TO_EV = 27.211386245988


def z_of(symbol: str) -> int:
    s = symbol.strip().capitalize()
    if s not in Z_OF:
        raise ValueError(f"unknown element {symbol!r}")
    return Z_OF[s]


def symbol_of(z: int) -> str:
    return SYMBOLS[z]


def covalent_radius(z: int) -> float:
    if z in COVALENT_RADIUS:
        return COVALENT_RADIUS[z]
    return float(_PT.GetRcovalent(z))


def mass(z: int) -> float:
    return float(_PT.GetAtomicWeight(z))
