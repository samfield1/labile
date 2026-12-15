// engine/tblite.ts against the Python reference (tests/goldens/tb/sp_*.json from tools/goldens/tb.py).
// Tolerances (docs/TS-REWRITE.md): energy 1e-8 Eh, gradient 1e-7 Eh/bohr, charges/wbo 1e-6,
// orbital energies 1e-7, coefficients 1e-6 up to sign / rotation inside degenerate blocks.
import { readdirSync } from 'node:fs';
import { resolve } from 'node:path';
import { beforeAll, describe, expect, it } from 'vitest';
import { ROOT, golden, maxAbsDiff } from '../helpers/golden';
import { TB, bondOrders, calculatorFor, clearCalculatorCache, homo, loadTblite, singlepoint, summary } from '../../app/src/engine/tblite';
import type { Method, MolJSON, TBResult } from '../../app/src/engine/types';
import { zOf } from '../../app/src/engine/elements';

const cases = golden<Record<string, MolJSON>>('cases.json');
const files = readdirSync(resolve(ROOT, 'tests/goldens/tb')).filter((f) => /^sp_.*_(gfn1|gfn2)(_water)?\.json$/.test(f)).sort();

const coords = (m: MolJSON) => m.atoms.map((a) => [a.x, a.y, a.z]);

/** Projector C_blk C_blk^T summed per degenerate block (invariant to sign and rotation in the block). */
function projectorDiff(ref: number[][], got: { n: number; m: number; a: Float64Array }, e: number[]): number {
  const nao = ref.length, nmo = ref[0].length;
  expect(got.n).toBe(nao);
  expect(got.m).toBe(nmo);
  let worst = 0;
  let s = 0;
  while (s < nmo) {
    let t = s + 1;
    while (t < nmo && Math.abs(e[t] - e[t - 1]) < 1e-6) t++;
    for (let i = 0; i < nao; i++) {
      for (let j = i; j < nao; j++) {
        let a = 0, b = 0;
        for (let k = s; k < t; k++) {
          a += ref[i][k] * ref[j][k];
          b += got.a[i * nmo + k] * got.a[j * nmo + k];
        }
        worst = Math.max(worst, Math.abs(a - b));
      }
    }
    s = t;
  }
  return worst;
}

beforeAll(async () => {
  await loadTblite();
});

describe('tblite single points vs Python goldens', () => {
  it('has goldens', () => {
    expect(files.length).toBe(18);
  });

  for (const f of files) {
    it(f.replace('.json', ''), () => {
      const g = golden<any>(`tb/${f}`);
      const mol = cases[g.case];
      const method = (g.method as string).split('/')[0] as Method;
      const tb = new TB(mol.atoms.map((a) => zOf(a.el)), { charge: mol.charge, uhf: mol.mult - 1, method, solvent: g.solvent });
      try {
        const r = tb.compute(coords(mol));
        expect(r.method).toBe(g.method);
        expect(Math.abs(r.energy - g.energy)).toBeLessThan(1e-8);
        expect(maxAbsDiff(r.gradient, g.gradient)).toBeLessThan(1e-7);
        expect(maxAbsDiff(r.charges, g.charges)).toBeLessThan(1e-6);
        expect(r.wbo.n).toBe(g.wbo.length);
        expect(maxAbsDiff(r.wbo.a, g.wbo)).toBeLessThan(1e-6);
        expect(r.orbitalEnergies.length).toBe(g.orbital_energies.length);
        expect(maxAbsDiff(r.orbitalEnergies, g.orbital_energies)).toBeLessThan(1e-7);
        expect(maxAbsDiff(r.occupations, g.occupations)).toBeLessThan(1e-6);
        expect(maxAbsDiff(r.dipole, g.dipole)).toBeLessThan(1e-6);
        expect(homo(r)).toBe(g.homo);
        expect(projectorDiff(g.coefficients, r.coefficients, g.orbital_energies)).toBeLessThan(1e-6);

        // summary(): same keys, strings equal, numbers within one unit of the rounding
        const s = summary(r);
        expect(s.method).toBe(g.summary.method);
        expect(s.homo).toBe(g.summary.homo);
        expect(Math.abs(s.energy_hartree - g.summary.energy_hartree)).toBeLessThan(1e-8);
        expect(Math.abs(s.dipole_debye - g.summary.dipole_debye)).toBeLessThan(1e-5);
        if (g.summary.gap_ev === null) expect(s.gap_ev).toBeNull();
        else expect(Math.abs((s.gap_ev as number) - g.summary.gap_ev)).toBeLessThan(1e-5);
        expect(maxAbsDiff(s.orbital_energies_ev, g.summary.orbital_energies_ev)).toBeLessThan(1.5e-4);
        expect(maxAbsDiff(s.occupations, g.summary.occupations)).toBeLessThan(1.5e-3);
        expect(maxAbsDiff(s.charges, g.summary.charges)).toBeLessThan(1.5e-4);

        const bo = bondOrders(r, 0.1);
        expect(bo.length).toBe(g.bond_orders_0p1.length);
        bo.forEach((b, k) => {
          expect([b[0], b[1]]).toEqual([g.bond_orders_0p1[k][0], g.bond_orders_0p1[k][1]]);
          expect(Math.abs(b[2] - g.bond_orders_0p1[k][2])).toBeLessThan(1e-6);
        });
      } finally {
        tb.dispose();
      }
    });
  }

  it('full=false gives identical energy and gradient', () => {
    const mol = cases.da_endo_ts;
    const a = new TB(mol.atoms.map((x) => zOf(x.el)), { charge: 0, method: 'GFN1-xTB' });
    const b = new TB(mol.atoms.map((x) => zOf(x.el)), { charge: 0, method: 'GFN1-xTB' });
    const ra = a.compute(coords(mol), { full: true });
    const rb = b.compute(coords(mol), { full: false });
    expect(rb.energy).toBe(ra.energy);
    expect(maxAbsDiff(rb.gradient, ra.gradient)).toBe(0);
    expect(rb.wbo.n).toBe(0);
    a.dispose();
    b.dispose();
  });

  it('open shell: allyl radical has one spin channel, wbo summed and symmetric', () => {
    const g = golden<any>('tb/sp_allyl_gfn2.json');
    expect(g.uhf).toBe(1);
    const r = singlepoint(cases.allyl, 'GFN2-xTB', null);
    expect(r.orbitalEnergies.length).toBe(17);
    expect(r.coefficients.n).toBe(17);
    expect(r.coefficients.m).toBe(17);
    for (let i = 0; i < r.wbo.n; i++) {
      expect(Math.abs(r.wbo.a[i * r.wbo.n + i])).toBeLessThan(1e-12);
      for (let j = 0; j < i; j++) expect(Math.abs(r.wbo.a[i * r.wbo.n + j] - r.wbo.a[j * r.wbo.n + i])).toBeLessThan(1e-10);
    }
    expect(r.occupations.reduce((x, y) => x + y, 0)).toBeCloseTo(17, 6);
    clearCalculatorCache();
  });

  for (const n of ['water', 'formamide']) {
    it(`IPEA1-xTB ${n}`, () => {
      const g = golden<any>(`tb/sp_${n}_ipea1.json`);
      const mol = cases[n];
      const tb = new TB(mol.atoms.map((a) => zOf(a.el)), { charge: mol.charge, uhf: mol.mult - 1, method: 'IPEA1-xTB' });
      const r = tb.compute(coords(mol));
      expect(r.method).toBe('IPEA1-xTB');
      expect(Math.abs(r.energy - g.energy)).toBeLessThan(1e-8);
      expect(maxAbsDiff(r.gradient, g.gradient)).toBeLessThan(1e-7);
      expect(maxAbsDiff(r.charges, g.charges)).toBeLessThan(1e-6);
      tb.dispose();
    });
  }
});

describe('timing (informational)', () => {
  for (const n of ['da_endo_ts', 'michael_ts']) {
    it(`GFN1 gradient call ${n}`, () => {
      const mol = cases[n];
      const tb = new TB(mol.atoms.map((a) => zOf(a.el)), { charge: mol.charge, method: 'GFN1-xTB' });
      const x0 = coords(mol);
      tb.compute(x0, { full: false });
      const reps = 20;
      const t0 = performance.now();
      for (let k = 0; k < reps; k++) tb.compute(x0.map((p, i) => [p[0] + 0.002 * ((k + i) % 3), p[1], p[2]]), { full: false });
      console.log(`GFN1 ${n} (${mol.atoms.length} atoms): ${((performance.now() - t0) / reps).toFixed(1)} ms per gradient call (warm, full=false)`);
      const t1 = performance.now();
      for (let k = 0; k < 5; k++) new TB(mol.atoms.map((a) => zOf(a.el)), { charge: mol.charge, method: 'GFN1-xTB' }).compute(x0, { full: false });
      console.log(`GFN1 ${n}: ${((performance.now() - t1) / 5).toFixed(1)} ms per cold call incl. calculator build`);
      tb.dispose();
    });
  }
});

describe('warm start, rescue, cache, errors', () => {
  // The SCF almost never fails on real inputs, so the smeared rescue calculator (max-iter 1000,
  // kT 0.005 Eh) is exercised directly through the private builders, against the Python hot calculator.
  for (const n of ['formamide', 'da_endo_ts', 'allyl']) {
    it(`rescue settings (smeared calculator) ${n} match Python`, () => {
      const g = golden<any>(`tb/hot_${n}_gfn1.json`);
      const mol = cases[n];
      const tb: any = new TB(mol.atoms.map((a) => zOf(a.el)), { charge: mol.charge, uhf: mol.mult - 1, method: 'GFN1-xTB' });
      tb.compute(coords(mol), { full: false });
      tb.makeCalc(true);
      tb.newResult();
      expect(tb.run()).toBeNull();
      const r = tb.collect(false) as TBResult;
      expect(Math.abs(r.energy - g.energy)).toBeLessThan(1e-8);
      expect(maxAbsDiff(r.gradient, g.gradient)).toBeLessThan(1e-7);
      tb.dispose();
    });
  }

  it('warm start after a small move reproduces a cold calculation', () => {
    const mol = cases.da_endo_ts;
    const nums = mol.atoms.map((a) => zOf(a.el));
    const x0 = coords(mol);
    const x1 = x0.map((p, i) => [p[0] + 0.01 * Math.sin(i), p[1] - 0.01 * Math.cos(i), p[2] + 0.005 * i * 0.1]);
    const warm = new TB(nums, { charge: 0, method: 'GFN1-xTB' });
    warm.compute(x0, { full: false });
    const rw = warm.compute(x1, { full: false });
    const cold = new TB(nums, { charge: 0, method: 'GFN1-xTB' });
    const rc = cold.compute(x1, { full: false });
    expect(Math.abs(rw.energy - rc.energy)).toBeLessThan(1e-8);
    expect(maxAbsDiff(rw.gradient, rc.gradient)).toBeLessThan(2e-5); // SCF convergence noise: warm and cold stop at different points
    warm.dispose();
    cold.dispose();
  });

  it('a big jump (> 0.5 bohr) is computed cold and still right', () => {
    const mol = cases.formamide;
    const nums = mol.atoms.map((a) => zOf(a.el));
    const g = golden<any>('tb/sp_formamide_gfn1.json');
    const tb = new TB(nums, { charge: 0, method: 'GFN1-xTB' });
    const shifted = coords(mol).map((p) => [p[0] + 3, p[1], p[2] - 1]); // translation by > 0.5 bohr
    tb.compute(shifted, { full: false });
    const r = tb.compute(coords(mol), { full: false });
    expect(Math.abs(r.energy - g.energy)).toBeLessThan(1e-8);
    tb.dispose();
  });

  it('calculator cache: same key shares a calculator, charge/solvent/method differ', () => {
    clearCalculatorCache();
    const a = calculatorFor(cases.formamide, 'GFN2-xTB', null);
    expect(calculatorFor(cases.formamide, 'GFN2-xTB', null)).toBe(a);
    expect(calculatorFor(cases.formamide, 'GFN2-xTB', 'water')).not.toBe(a);
    expect(calculatorFor(cases.formamide, 'GFN1-xTB', null)).not.toBe(a);
    expect(calculatorFor({ ...cases.formamide, charge: 1 }, 'GFN2-xTB', null)).not.toBe(a);
    clearCalculatorCache();
  });

  it('singlepoint throws without a charge (never inferred)', () => {
    const { charge: _c, ...noCharge } = cases.water;
    expect(() => singlepoint(noCharge as unknown as MolJSON, 'GFN1-xTB', null)).toThrow(/charge is required/);
  });

  it('readable tblite error text (error-message ABI)', () => {
    const tb = new TB([8, 1, 1], { charge: 0, uhf: 3, method: 'GFN2-xTB' }); // 8 electrons, 3 unpaired
    try {
      tb.compute([[0, 0, 0.1], [0, 0.75, -0.47], [0, -0.75, -0.47]]);
      throw new Error('should have thrown');
    } catch (e) {
      expect(String((e as Error).message)).toMatch(/not compatible/);
    }
    tb.dispose();
    const bad = new TB([8, 1, 1], { charge: 0, method: 'GFN2-xTB', solvent: 'notasolvent' });
    expect(() => bad.compute([[0, 0, 0.1], [0, 0.75, -0.47], [0, -0.75, -0.47]])).toThrow(/solvent/i);
    bad.dispose();
  });

  it('unknown method is refused', () => {
    expect(() => new TB([1, 1], { method: 'GFN0-xTB' as Method })).toThrow(/not available/);
  });
});
void ({} as TBResult);
