// Element data, ported from src/labile/elements.py (branch desktop).
// Covalent radii: Pyykko & Atsumi single-bond set (Chem. Eur. J. 2009, 15, 186); elements outside
// that table use RDKit periodic-table values, exactly as elements.covalent_radius does (dumped
// from RDKit 2026.09.3 when this file was generated, so the browser needs no RDKit for this).

// prettier-ignore
export const SYMBOLS: readonly string[] = ['X', 'H', 'He', 'Li', 'Be', 'B', 'C', 'N', 'O', 'F', 'Ne', 'Na', 'Mg', 'Al', 'Si', 'P', 'S', 'Cl', 'Ar', 'K', 'Ca', 'Sc', 'Ti', 'V', 'Cr', 'Mn', 'Fe', 'Co', 'Ni', 'Cu', 'Zn', 'Ga', 'Ge', 'As', 'Se', 'Br', 'Kr', 'Rb', 'Sr', 'Y', 'Zr', 'Nb', 'Mo', 'Tc', 'Ru', 'Rh', 'Pd', 'Ag', 'Cd', 'In', 'Sn', 'Sb', 'Te', 'I', 'Xe', 'Cs', 'Ba', 'La', 'Ce', 'Pr', 'Nd', 'Pm', 'Sm', 'Eu', 'Gd', 'Tb', 'Dy', 'Ho', 'Er', 'Tm', 'Yb', 'Lu', 'Hf', 'Ta', 'W', 'Re', 'Os', 'Ir', 'Pt', 'Au', 'Hg', 'Tl', 'Pb', 'Bi', 'Po', 'At', 'Rn'];

// prettier-ignore
const RCOV: readonly number[] = [0.0, 0.32, 0.46, 1.33, 1.02, 0.85, 0.75, 0.71, 0.63, 0.64, 0.67, 1.55, 1.39, 1.26, 1.16, 1.11, 1.03, 0.99, 0.96, 1.96, 1.71, 1.48, 1.36, 1.34, 1.22, 1.19, 1.16, 1.11, 1.1, 1.12, 1.18, 1.24, 1.21, 1.21, 1.16, 1.14, 1.17, 2.1, 1.85, 1.63, 1.54, 1.47, 1.38, 1.28, 1.25, 1.25, 1.2, 1.28, 1.36, 1.42, 1.4, 1.4, 1.36, 1.33, 1.31, 2.44, 2.15, 2.07, 2.04, 2.03, 2.01, 1.99, 1.98, 1.98, 1.96, 1.94, 1.92, 1.92, 1.89, 1.9, 1.87, 1.87, 1.75, 1.7, 1.62, 1.51, 1.44, 1.22, 1.23, 1.24, 1.33, 1.45, 1.46, 1.48, 1.4, 1.5, 1.5];

// prettier-ignore
const MASS: readonly number[] = [0.0, 1.008, 4.003, 6.941, 9.012, 10.812, 12.011, 14.007, 15.999, 18.998, 20.18, 22.99, 24.305, 26.982, 28.086, 30.974, 32.067, 35.453, 39.948, 39.098, 40.078, 44.956, 47.867, 50.944, 51.996, 54.938, 55.845, 58.933, 58.693, 63.546, 65.39, 69.723, 72.61, 74.922, 78.96, 79.904, 83.8, 85.468, 87.62, 88.906, 91.224, 92.906, 95.94, 98.0, 101.07, 102.906, 106.42, 107.868, 112.412, 114.818, 118.711, 121.76, 127.6, 126.904, 131.29, 132.905, 137.328, 138.906, 140.116, 140.908, 144.24, 145.0, 150.36, 151.964, 157.25, 158.925, 162.5, 164.93, 167.26, 168.934, 173.04, 174.967, 178.49, 180.948, 183.84, 186.207, 190.23, 192.217, 195.078, 196.967, 200.59, 204.383, 207.2, 208.98, 209.0, 210.0, 222.0];

const Z_OF: Record<string, number> = Object.fromEntries(SYMBOLS.map((s, z) => [s, z]));

// Constants exactly as elements.py (the reference) defines them. tbworker.js used CODATA 2018
// bohr (0.529177210903); the 1e-11 relative difference is below every golden tolerance.
export const BOHR_TO_ANGSTROM = 0.52917721092;
export const ANGSTROM_TO_BOHR = 1.0 / 0.52917721092;
export const HARTREE_TO_KCAL = 627.5094740631;
export const HARTREE_TO_EV = 27.211386245988;

export function zOf(symbol: string): number {
  const s = symbol.trim();
  const c = s.charAt(0).toUpperCase() + s.slice(1).toLowerCase();
  const z = Z_OF[c];
  if (z === undefined || z === 0) throw new Error(`unknown element ${JSON.stringify(symbol)}`);
  return z;
}

export function symbolOf(z: number): string {
  const s = SYMBOLS[z];
  if (s === undefined) throw new Error(`no element with Z = ${z}`);
  return s;
}

export function covalentRadius(z: number): number {
  const r = RCOV[z];
  if (r === undefined) throw new Error(`no covalent radius for Z = ${z}`);
  return r;
}

export function mass(z: number): number {
  return MASS[z];
}
