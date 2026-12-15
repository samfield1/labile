// Shared types for the browser engine. Everything numeric follows the Python reference
// (branch `desktop`) unit for unit: coordinates in Angstrom on the wire, Bohr inside tblite and
// the basis code, energies in Hartree unless a field name says otherwise.

/** The editor's molecule, the wire format of molecule.Molecule.to_json. Bond orders are floats
 *  (commitment 1). Charge is required and never inferred (commitment: charge is explicit). */
export interface MolJSON {
  atoms: { el: string; x: number; y: number; z: number }[];
  bonds: { i: number; j: number; order: number }[];
  charge: number;
  mult: number;
  title?: string;
}

/** Dense row-major matrix: element (i, j) is a[i * m + j]; n rows, m columns. */
export interface Mat {
  n: number;
  m: number;
  a: Float64Array;
}

export function mat(n: number, m: number, a?: Float64Array): Mat {
  return { n, m, a: a ?? new Float64Array(n * m) };
}

/** One contracted shell, normalised as basis.shells_for does: `coefs` multiply NORMALISED
 *  primitives and the contracted function has unit norm. */
export interface Shell {
  l: number;
  exps: Float64Array;
  coefs: Float64Array;
}

/** GFN basis level: 1 = GFN1-xTB, 2 = GFN2-xTB, 0 = no exported basis (IPEA1-xTB). */
export type BasisLevel = 0 | 1 | 2;

export type Method = 'GFN1-xTB' | 'GFN2-xTB' | 'IPEA1-xTB';

/** engines/tb.py TBResult. `method` carries the solvent suffix, e.g. "GFN2-xTB/ALPB(water)". */
export interface TBResult {
  method: string;
  energy: number; // Hartree
  gradient: Float64Array; // 3n, Hartree/Bohr, atom-major (x0 y0 z0 x1 ...)
  charges: Float64Array; // n
  wbo: Mat; // n x n, spin-summed Wiberg/Mayer orders
  orbitalEnergies: Float64Array; // nmo, Hartree
  occupations: Float64Array; // nmo
  coefficients: Mat; // nao x nmo, tblite AO order (s; p: y z x; d: m = -2..2)
  dipole: Float64Array; // 3, e*Bohr
}

/** A long job's progress frame (server.py _run_job cb). */
export interface Frame {
  step: number;
  coords: number[][];
  energy_hartree: number;
  restraint_ev: number;
  fmax: number;
  method: string;
}

export type Emit = (msg: Record<string, unknown>) => void;
