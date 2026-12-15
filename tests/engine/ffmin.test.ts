// Minimize ('ffmin' job) vs tsff.minimize through server._run_job (tools/goldens/prep_goldens.py).
import { beforeAll, describe, expect, it } from 'vitest';
import params from '../../app/src/data/tsparams.json';
import { golden, maxAbsDiff } from '../helpers/golden';
import { covalentRadius } from '../../app/src/engine/elements';
import { ANGLE_BD, K_ANGLE, K_DIST, tsLength } from '../../app/src/engine/ffmin';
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
      expect(dx).toBeLessThan(1e-6);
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
      const z = (e: string) => Object.entries(params.symbol).find(([, s]) => s === e)![0];
      const want = tsLength(Number(z(a.el)), Number(z(q.el)));
      expect(Math.abs(d - want)).toBeLessThan(0.05);
    }
  });
  it('rejects a molecule without a charge', async () => {
    const c = golden<any[]>('prep/ffmin.json')[0];
    const { charge: _c, ...rest } = c.molecule;
    await expect(ffmin({ molecule: rest as unknown as MolJSON }, () => {})).rejects.toThrow('charge is required and is never inferred');
  });
});

describe('constants', () => {
  it('tsparams.json radii equal elements.ts and the ratio table is tsff.TS_RATIO', () => {
    for (const [z, r] of Object.entries(params.covalent_radius)) expect(covalentRadius(Number(z))).toBe(r);
    expect(params.ratio).toEqual({ 'C-C': 1.4807, 'C-N': 1.2929, 'N-N': 1.1996, 'H-N': 1.2504, 'Br-C': 1.3779, 'C-I': 1.256, 'C-H': 1.2938, 'B-H': 1.3041 });
    expect(params.default_ratio).toBe(1.2822);
    expect(params.partial_hi).toBe(0.85);
    expect(tsLength(6, 6)).toBeCloseTo(1.4807 * 1.5, 12);
    expect(tsLength(7, 1)).toBeCloseTo(1.2504 * (0.71 + 0.32), 12); // H-N: sorted key
    expect(tsLength(8, 8)).toBeCloseTo(1.2822 * 1.26, 12); // default ratio
    expect([ANGLE_BD, K_DIST, K_ANGLE]).toEqual([107, 3000, 60]);
  });
});
