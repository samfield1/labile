// GFN TS job: server.py `_run_job('gfnts')` in TypeScript. The ts20 benchmark protocol: GFN1-xTB
// relax with every partial bond (0 < order < PARTIAL_HI) held at its calibrated TS length
// (tsff.ts_length, harmonic k = 30 eV/A^2) plus any user restraints, fmax 0.03 eV/A, at most 300
// steps; then one GFN2-xTB single point on that structure for the energy.
// Level of theory: "GFN2-xTB // GFN1-xTB restrained" (GFN1 builds the geometry, GFN2 scores it).
// `energy_gfn1` is the unrestrained GFN1 energy at the final geometry; the restraint energy is
// never included in a reported energy.

import params from '../data/tsparams.json';
import { covalentRadius, symbolOf, zOf } from './elements';
import { normalizedBonds, relax, restraintFromJSON, type Restraint } from './optimizer';
import { TB, npRound } from './tblite';
import type { Emit, Frame, MolJSON } from './types';

/** Drawn half bond -> bond order below which a bond is partial (bonds.PARTIAL_HI, 0.85). */
export const PARTIAL_HI: number = params.partial_hi;

/** tsff.ts_length: length (A) of a drawn half bond in a typical TS, ratio x (rcov_i + rcov_j). */
export function tsLength(z1: number, z2: number): number {
  const key = [symbolOf(z1), symbolOf(z2)].sort().join('-');
  const ratio = (params.ratio as Record<string, number>)[key] ?? params.default_ratio;
  return ratio * (covalentRadius(z1) + covalentRadius(z2));
}

export interface GfnTsOptions {
  /** msg.restraints: tsclean.Restraint.from_json dicts, applied after the partial-bond ones. */
  restraints?: unknown[] | null;
  /** msg.params.stream_every: emit every n-th frame (default 1). */
  streamEvery?: number;
}

export const GFNTS_ENGINE = 'tblite (WebAssembly, in browser)';

/** Run the job. `emit` receives {type:'frame', step, coords (4 dp), energy_hartree, restraint_ev,
 *  fmax, method} per optimiser step. Returns the result dict of server._run_job('gfnts') plus
 *  `engine`. tblite must be loaded (await loadTblite()). */
export function gfnts(mol: MolJSON, solvent: string | null, emit: Emit, opts: GfnTsOptions = {}): Record<string, unknown> {
  if (mol.charge === undefined || mol.charge === null) throw new Error('charge is required and is never inferred');
  const every = Math.max(1, Math.trunc(opts.streamEvery ?? 1));
  const numbers = mol.atoms.map((a) => zOf(a.el));
  const partial = [...normalizedBonds(mol).values()].filter((b) => b.order > 0 && b.order < PARTIAL_HI);
  const held: Restraint[] = partial.map((b) => ({
    kind: 'distance',
    atoms: [b.i, b.j],
    target: tsLength(numbers[b.i], numbers[b.j]),
    k: 30.0,
    source: 'partial-bond',
  }));
  const user = (opts.restraints ?? []).map(restraintFromJSON);
  const uhf = Math.trunc(mol.mult ?? 1) - 1;
  const cb = (fr: Frame) => {
    if (fr.step % every === 0) {
      emit({
        type: 'frame',
        step: fr.step,
        coords: fr.coords.map((p) => p.map((c) => npRound(c, 4))),
        energy_hartree: fr.energy_hartree,
        restraint_ev: fr.restraint_ev,
        fmax: fr.fmax,
        method: fr.method,
      });
    }
  };
  const res = relax(mol, [...held, ...user], { method: 'GFN1-xTB', solvent, fmax: 0.03, maxSteps: 300, callback: cb });
  const c2 = new TB(numbers, { charge: mol.charge, uhf, method: 'GFN2-xTB', solvent });
  let e2: number;
  try {
    e2 = c2.compute(res.mol.atoms.map((a) => [a.x, a.y, a.z]), { full: false }).energy;
  } finally {
    c2.dispose();
  }
  return {
    ...res.toJSON(),
    energy_hartree: e2,
    energy_gfn1: res.energyHartree,
    method: 'GFN2-xTB // GFN1-xTB restrained',
    n_partial: partial.length,
    note: `${partial.length} partial bond(s) held at calibrated TS lengths; energy = GFN2 single point`,
    engine: GFNTS_ENGINE,
  };
}
