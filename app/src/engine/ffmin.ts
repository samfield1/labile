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
// Targets come from `tsLength`: drawn half bond -> ratio x (rcov_i + rcov_j), the ratio fitted on
// published DFT transition states (benchmarks/ts20/calib.json, training papers only; the table is
// data/tsparams.json). This is a proxy for the real thing, the saddle of a QM surface; it
// reproduces the median TS, not a specific early or late one (the spread for forming C-C is
// ~0.2 A on the training data). The result is a force-field geometry; it has no energy that means
// anything across molecules (MMFF94 or UFF kcal/mol, restraint terms included).
import params from '../data/tsparams.json';
import { covalentRadius, symbolOf } from './elements';
import { PARTIAL_HI, rdkitGraph, type Mol } from './molecule';
import { ff, type Constraint } from './rdkit';

/** Burgi-Dunitz / Houk approach angle (deg) for attack at an sp2 centre. */
export const ANGLE_BD = 107.0;
/** Stiffness of half-bond distance terms (kcal/mol/A^2) and of approach angles (kcal/mol/rad^2). */
export const K_DIST = 3000.0;
export const K_ANGLE = 60.0;

/** tsff.ts_length (same table as gfnts.tsLength, kept here so Minimize does not load tblite). */
export function tsLength(z1: number, z2: number): number {
  const key = [symbolOf(z1), symbolOf(z2)].sort().join('-');
  const ratio = (params.ratio as Record<string, number>)[key] ?? params.default_ratio;
  return ratio * (covalentRadius(z1) + covalentRadius(z2));
}

export interface MinimizeInfo {
  ff: 'MMFF94' | 'UFF';
  ff_converged: boolean;
  n_angle_terms: number;
  /** kcal/mol in the force field named by `ff`, constraint terms included */
  ff_energy: number;
}

/** Relax coords on MMFF94 (UFF fallback) + half-bond terms. RDKit must be loaded. `targets`
 *  (pair "i,j" -> length) defaults to the calibrated ts_length of every partial bond. */
export function minimize(
  mol: Mol, coords: number[][], targets?: Map<string, number> | null, maxIters = 2000,
): { coords: number[][]; info: MinimizeInfo } {
  const partial = mol.bonds.filter((b) => b[2] > 0 && b[2] < PARTIAL_HI);
  const tg = new Map<string, number>();
  if (targets) for (const [k, v] of targets) tg.set(k, v);
  else for (const [i, j] of partial) tg.set(`${i},${j}`, tsLength(mol.numbers[i], mol.numbers[j]));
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
    if (partners.length >= 2) { // SN2 carbon or transferring H: collinear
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
  return { coords: r.coords, info: { ff: r.ff, ff_converged: r.converged, n_angle_terms: nAng, ff_energy: r.energy } };
}
