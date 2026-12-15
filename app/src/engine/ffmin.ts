// Partial-bond force field v0 (Minimize): a TS-shaped minimum in milliseconds, no quantum chemistry.
// Port of tsff.minimize (desktop reference) on the RDKit wasm force field binding.
//
// The drawn graph minus its half bonds is an ordinary molecule (or several), so MMFF94 types it.
// The half bonds are added as stiff harmonic distance terms, plus approach-angle terms at their
// ends:
//   * Burgi-Dunitz: a nucleophile attacking an sp2 atom A (A has a drawn order >= 1.25 to some
//     neighbour N) holds Nu...A=N near ANGLE_BD;
//   * collinear: an atom with two half bonds (SN2 carbon, transferring H) holds them at 180 deg.
// UFF is the fallback when MMFF cannot type the graph (radicals, odd valences).
//
// Targets come from bondlength.bondLength at the drawn order (UFF rest length with a half-bond
// Pauling factor; the same length the editor draws), the factor fitted on
// published DFT transition states (tools/bondlength/fit.py, ts20 training papers only; the table is
// data/uff.json). This is a proxy for the real thing, the saddle of a QM surface; it
// reproduces the median TS, not a specific early or late one (the spread for forming C-C is
// ~0.2 A on the training data). The result is a force-field geometry; it has no energy that means
// anything across molecules (MMFF94 or UFF kcal/mol, restraint terms included).
import { bondEnds, bondLength } from './bondlength';
import { symbolOf } from './elements';
import { PARTIAL_HI, rdkitGraph, type Mol } from './molecule';
import { ff, type Constraint } from './rdkit';

/** Burgi-Dunitz / Houk approach angle (deg) for attack at an sp2 centre. */
export const ANGLE_BD = 107.0;
/** Stiffness of half-bond distance terms (kcal/mol/A^2) and of approach angles (kcal/mol/rad^2). */
export const K_DIST = 3000.0;
export const K_ANGLE = 60.0;


/** Elements treated as metals: everything except H, the noble gases and the main-group
 *  nonmetals and metalloids (B C N O F Si P S Cl As Se Br Te I At). */
const NONMETAL = new Set([1, 2, 5, 6, 7, 8, 9, 10, 14, 15, 16, 17, 18, 33, 34, 35, 36, 52, 53, 54, 85, 86]);
export function isMetal(z: number): boolean {
  return !NONMETAL.has(z);
}

/** The force field can silently drop atoms it cannot type (RDKit UFF has no parameters for, e.g.,
 *  4-coordinate Pd), and the minimiser then throws them out of the molecule while still reporting
 *  success. Refuse any result with an atom moved more than 5 A or two atoms closer than 0.5 A. */
function checkSane(mol: Mol, before: number[][], after: number[][], ffName: string): void {
  const sym = (i: number) => symbolOf(mol.numbers[i]);
  const metals = [...new Set(mol.numbers.filter(isMetal).map((z) => symbolOf(z)))];
  const hint = metals.length
    ? ` This molecule contains ${metals.join(', ')}; the force field (${ffName}) has no usable parameters for ` +
      `${metals.length > 1 ? 'them' : 'it'} in this bonding. Use GFN TS instead (GFN1-xTB handles metals).`
    : ` Force field: ${ffName}.`;
  for (let i = 0; i < after.length; i++) {
    const dx = Math.hypot(after[i][0] - before[i][0], after[i][1] - before[i][1], after[i][2] - before[i][2]);
    if (!Number.isFinite(dx) || dx > 5) {
      throw new Error(`Minimize failed: ${sym(i)}${i + 1} moved ${Number.isFinite(dx) ? dx.toFixed(0) + ' A' : 'to NaN'}.${hint}`);
    }
  }
  for (let i = 0; i < after.length; i++) {
    for (let j = i + 1; j < after.length; j++) {
      const d = Math.hypot(after[i][0] - after[j][0], after[i][1] - after[j][1], after[i][2] - after[j][2]);
      if (d < 0.5) throw new Error(`Minimize failed: ${sym(i)}${i + 1} and ${sym(j)}${j + 1} collapsed to ${d.toFixed(2)} A.${hint}`);
    }
  }
}

export interface MinimizeInfo {
  ff: 'MMFF94' | 'UFF';
  ff_converged: boolean;
  n_angle_terms: number;
  /** kcal/mol in the force field named by `ff`, constraint terms included */
  ff_energy: number;
}

/** Relax coords on MMFF94 (UFF fallback) + half-bond terms. RDKit must be loaded. `targets`
 *  (pair "i,j" -> length) defaults to bondLength of every partial bond at its drawn order. */
export function minimize(
  mol: Mol, coords: number[][], targets?: Map<string, number> | null, maxIters = 2000,
): { coords: number[][]; info: MinimizeInfo } {
  const partial = mol.bonds.filter((b) => b[2] > 0 && b[2] < PARTIAL_HI);
  const tg = new Map<string, number>();
  if (targets) for (const [k, v] of targets) tg.set(k, v);
  else for (const [i, j, n] of partial) {
    tg.set(`${i},${j}`, bondLength(...bondEnds((k) => symbolOf(mol.numbers[k]), mol.bonds, i, j, n), n));
  }
  const pairs = [...tg].map(([k, t]) => [...k.split(',').map(Number), t] as [number, number, number]);

  const graph = rdkitGraph(mol, true);
  graph.coords = coords.map((c) => c.slice());

  const constraints: Constraint[] = pairs.map(([i, j, t]) => ({
    kind: 'distance', i, j, relative: false, min: t, max: t, k: K_DIST,
  }));
  // approach angles
  const hp = new Map<number, number[]>();
  for (const [i, j] of pairs) {
    if (!hp.has(i)) hp.set(i, []);
    hp.get(i)!.push(j);
    if (!hp.has(j)) hp.set(j, []);
    hp.get(j)!.push(i);
  }
  let nAng = 0;
  for (const [a, partners] of hp) {
    // Approach-angle rules are organic conventions; a metal centre (or a metal partner) gets none.
    if (isMetal(mol.numbers[a]) || partners.some((p) => isMetal(mol.numbers[p]))) continue;
    if (partners.length > 2) continue;
    if (partners.length === 2) { // SN2 carbon or transferring H: collinear
      constraints.push({ kind: 'angle', i: partners[0], j: a, k_atom: partners[1], relative: false, min: 180, max: 180, k: K_ANGLE });
      nAng++;
      continue;
    }
    const nu = partners[0];
    // first pi neighbour in the drawn bond order (order >= 1.25)
    let nb = -1;
    for (const [x, y, o] of mol.bonds) {
      if (o >= 1.25 && (x === a || y === a)) {
        nb = x === a ? y : x;
        break;
      }
    }
    if (nb >= 0) {
      constraints.push({ kind: 'angle', i: nu, j: a, k_atom: nb, relative: false, min: ANGLE_BD, max: ANGLE_BD, k: K_ANGLE });
      nAng++;
    }
  }
  const r = ff(graph, { sanitize: 'partial', forcefield: 'auto', ignoreInterfragInteractions: false, maxIters, constraints });
  checkSane(mol, coords, r.coords, r.ff);
  return { coords: r.coords, info: { ff: r.ff, ff_converged: r.converged, n_angle_terms: nAng, ff_energy: r.energy } };
}
