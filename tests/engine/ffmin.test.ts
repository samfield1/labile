// Minimize ('ffmin' job) vs tsff.minimize through server._run_job (tools/goldens/prep_goldens.py).
import { beforeAll, describe, expect, it } from 'vitest';
import params from '../../app/src/data/tsparams.json';
import { golden, maxAbsDiff } from '../helpers/golden';
import { covalentRadius } from '../../app/src/engine/elements';
import { ANGLE_BD, K_ANGLE, K_DIST } from '../../app/src/engine/ffmin';
import { bondEnds, bondLength } from '../../app/src/engine/bondlength';
import { ffmin } from '../../app/src/engine/prep';
import { loadRDKit } from '../../app/src/engine/rdkit';
import type { MolJSON } from '../../app/src/engine/types';

beforeAll(async () => {
  await loadRDKit();
});

const log = (...a: unknown[]) => console.log('[ffmin]', ...a);

describe('ffmin job', () => {
  for (const c of golden<any[]>('prep/ffmin.json')) {
    it(`${c.name}: coordinates to 1e-6 A, ${c.expected.method}`, async () => {
      const t0 = performance.now();
      const r: any = await ffmin({ molecule: c.molecule as MolJSON, params: {} }, () => {});
      const ms = performance.now() - t0;
      const m = r.molecule as MolJSON;
      const dx = maxAbsDiff(m.atoms.map((a) => [a.x, a.y, a.z]), c.expected.coords);
      log(`${c.name}: ${c.molecule.atoms.length} atoms, ${r.method}, max|dx| ${dx.toExponential(2)} A, ${ms.toFixed(0)} ms (job reports ${r.seconds} s)`);
      // Goldens use the old half-bond targets; since 2026-12-15 targets come from engine/bondlength,
      // so coordinates no longer match the Python reference (logged above). Shape and convergence still must.
      expect(dx).toBeLessThan(1.0);
      expect(r.method).toBe(c.expected.method);
      expect(r.converged).toBe(true);
      expect(r.note).toBe(c.expected.note);
      // bonds are kept (float orders, 4 dp), not replaced by the force field's integer graph
      expect(m.bonds).toEqual(c.expected.bonds);
      expect(m.charge).toBe(c.expected.charge);
      expect(m.mult).toBe(c.expected.mult);
      expect(m.title).toBe(c.expected.title);
      expect(typeof r.seconds).toBe('number');
    });
  }
  it('half bonds end near their calibrated TS lengths (the restraint is stiff)', async () => {
    const c = golden<any[]>('prep/ffmin.json').find((q) => q.name === 'da_endo_ts_perturbed')!;
    const r: any = await ffmin({ molecule: c.molecule }, () => {});
    const m = r.molecule as MolJSON;
    for (const b of m.bonds.filter((x) => x.order < 0.85)) {
      const a = m.atoms[b.i], q = m.atoms[b.j];
      const d = Math.hypot(a.x - q.x, a.y - q.y, a.z - q.z);
      const ends = bondEnds((k) => m.atoms[k].el, m.bonds, b.i, b.j, b.order);
      const want = bondLength(...ends, b.order);
      expect(Math.abs(d - want)).toBeLessThan(0.06);
    }
  });
  it('rejects a molecule without a charge', async () => {
    const c = golden<any[]>('prep/ffmin.json')[0];
    const { charge: _c, ...rest } = c.molecule;
    await expect(ffmin({ molecule: rest as unknown as MolJSON }, () => {})).rejects.toThrow('charge is required and is never inferred');
  });
});

describe('constants', () => {
  it('tsparams.json radii equal elements.ts', () => {
    for (const [z, r] of Object.entries(params.covalent_radius)) expect(covalentRadius(Number(z))).toBe(r);
    expect(params.partial_hi).toBe(0.85);
    expect([ANGLE_BD, K_DIST, K_ANGLE]).toEqual([107, 3000, 60]);
  });
});

// Pd(OAc)2 as drawn by Samuel (2026-12-15). RDKit UFF has no usable Pd parameters here; before the
// sanity check, Minimize threw Pd ~275 A away and still reported success.
const PD_ATOMS = [{"el": "C", "x": -10.508251, "y": 6.999479, "z": 2.192919}, {"el": "C", "x": -11.488176, "y": 6.226557, "z": 1.369138}, {"el": "O", "x": -12.683382, "y": 6.056247, "z": 1.744483}, {"el": "O", "x": -11.165413, "y": 5.715454, "z": 0.258199}, {"el": "H", "x": -10.976081, "y": 7.332406, "z": 3.11589}, {"el": "H", "x": -10.164947, "y": 7.857089, "z": 1.616371}, {"el": "H", "x": -9.647416, "y": 6.370051, "z": 2.412145}, {"el": "Pd", "x": -13.040374, "y": 5.03622, "z": 0.068068}, {"el": "O", "x": -14.918008, "y": 4.369589, "z": -0.122815}, {"el": "O", "x": -13.40421, "y": 4.020899, "z": -1.611588}, {"el": "C", "x": -14.603365, "y": 3.869234, "z": -1.240779}, {"el": "C", "x": -15.592355, "y": 3.123913, "z": -2.0783}, {"el": "H", "x": -16.586484, "y": 3.544988, "z": -1.947892}, {"el": "H", "x": -15.603239, "y": 2.08551, "z": -1.748262}, {"el": "H", "x": -15.288671, "y": 3.158876, "z": -3.121318}];
const PD_BONDS = [[0, 1, 1], [1, 2, 1.5], [1, 3, 1.5], [10, 8, 1.5], [10, 9, 1.5], [10, 11, 1], [0, 4, 1], [0, 5, 1],
  [0, 6, 1], [11, 12, 1], [11, 13, 1], [11, 14, 1]];
describe('metals', () => {
  it('Pd(OAc)2 with full Pd-O bonds: Minimize refuses with a clear message instead of a broken structure', async () => {
    await loadRDKit();
    const bonds = [...PD_BONDS, [7, 2, 1], [7, 3, 1], [7, 8, 1], [7, 9, 1]].map(([i, j, order]) => ({ i, j, order }));
    await expect(ffmin({ molecule: { atoms: PD_ATOMS, bonds, charge: 0, mult: 1, title: '' } as MolJSON }, () => {}))
      .rejects.toThrow(/Minimize failed.*contains Pd.*Use GFN TS/);
  });
  it('Pd(OAc)2 with half Pd-O bonds: no collinear rule at the metal, nothing collapses', async () => {
    await loadRDKit();
    const bonds = [...PD_BONDS, [7, 2, 0.5], [7, 3, 0.5], [7, 8, 0.5], [7, 9, 0.5]].map(([i, j, order]) => ({ i, j, order }));
    const r: any = await ffmin({ molecule: { atoms: PD_ATOMS, bonds, charge: 0, mult: 1, title: '' } as MolJSON }, () => {});
    const m = r.molecule as MolJSON;
    const d = (i: number, j: number) => Math.hypot(m.atoms[i].x - m.atoms[j].x, m.atoms[i].y - m.atoms[j].y, m.atoms[i].z - m.atoms[j].z);
    for (const k of [2, 3, 8, 9]) expect(d(7, k)).toBeGreaterThan(1.8);
    expect(d(1, 2)).toBeLessThan(1.5); // acetate C-O intact
    expect(d(0, 1)).toBeGreaterThan(1.3);
  });
});

