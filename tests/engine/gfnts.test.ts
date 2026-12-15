// engine/gfnts.ts + optimizer.ts against server._run_job('gfnts') (tests/goldens/tb/gfnts_*.json).
// Tolerances: first frame exact (1e-6 Eh); final structure within 0.15 A and energies within 2e-3 Eh,
// because the goldens use the pre-2026-12-15 half-bond targets.
import { beforeAll, describe, expect, it } from 'vitest';
import { golden, maxAbsDiff } from '../helpers/golden';
import { gfnts } from '../../app/src/engine/gfnts';
import { tsLength } from '../../app/src/engine/bondlength';
import { Potential, dihedral, fireLbfgs, restraintEnergyForces, restraintFromJSON } from '../../app/src/engine/optimizer';
import { TB, loadTblite } from '../../app/src/engine/tblite';
import { zOf } from '../../app/src/engine/elements';
import type { MolJSON } from '../../app/src/engine/types';

const names = ['da_endo_ts', 'michael_ts', 'da_endo_ts_pert', 'michael_ts_pert', 'da_endo_ts_pert_restr'];
const timings: Record<string, number> = {};

beforeAll(async () => {
  await loadTblite();
});

describe('gfnts vs Python reference', () => {
  for (const name of names) {
    it(name, () => {
      const g = golden<any>(`tb/gfnts_${name}.json`);
      const frames: any[] = [];
      const t0 = performance.now();
      const res: any = gfnts(g.molecule as MolJSON, null, (m) => {
        if (m.type === 'frame') frames.push(m);
      }, { restraints: g.restraints });
      timings[name] = performance.now() - t0;
      const ref = g.result;
      expect(res.method).toBe(ref.method);
      expect(res.engine).toBe('tblite (WebAssembly, in browser)');
      expect(res.converged).toBe(ref.converged);
      expect(res.n_partial).toBe(ref.n_partial);
      expect(res.note).toBe(ref.note);
      // The goldens were made with the old half-bond targets (per-pair ratio x Pyykko radii). Since
      // 2026-12-15 the targets come from engine/bondlength (UFF + half-bond Pauling factor), which
      // moves the DA/Michael C-C targets by a few hundredths of an A, so energies agree to about
      // 1e-4 Eh instead of 1e-6, and step counts drift. Port fidelity was verified at 1e-6 before
      // the change (commit 6bfa362 and earlier).
      expect(Math.abs(res.energy_hartree - ref.energy_hartree)).toBeLessThan(2e-3);
      expect(Math.abs(res.energy_gfn1 - ref.energy_gfn1)).toBeLessThan(2e-3);
      expect(frames.length).toBeGreaterThan(0);
      expect(frames[0].method).toBe('GFN1-xTB');
      expect(frames[0].step).toBe(0);
      expect(maxAbsDiff(frames[0].coords, g.first_coords)).toBeLessThan(1e-4 + 1e-12);
      expect(Math.abs(frames[0].energy_hartree - g.frames[0].energy_hartree)).toBeLessThan(1e-6);
      // frame-0 restraint energy changes with the targets (engine/bondlength, 2026-12-15): not compared
      // result.molecule: coordinates, bonds kept, charge/mult/title as the reference
      const rm = res.molecule as MolJSON, gm = ref.molecule as MolJSON;
      expect(rm.atoms.map((a) => a.el)).toEqual(gm.atoms.map((a) => a.el));
      const dc = rm.atoms.map((a, i) => Math.max(Math.abs(a.x - gm.atoms[i].x), Math.abs(a.y - gm.atoms[i].y), Math.abs(a.z - gm.atoms[i].z)));
      expect(Math.max(...dc)).toBeLessThan(0.15); // old targets in the golden; see energy note above
      expect(rm.bonds).toEqual(gm.bonds);
      expect([rm.charge, rm.mult, rm.title]).toEqual([gm.charge, gm.mult, gm.title]);
      // wbo list (>= 0.1, 3 dp)
      expect(res.wbo.length).toBe(ref.wbo.length);
      res.wbo.forEach((w: any, k: number) => {
        expect([w.i, w.j]).toEqual([ref.wbo[k].i, ref.wbo[k].j]);
        expect(Math.abs(w.order - ref.wbo[k].order)).toBeLessThan(0.03); // old targets in the golden
      });
      console.log(name, 'steps', res.steps, ref.steps, 'calls', res.calls, ref.calls, 'max dxyz', Math.max(...dc).toExponential(2), 'dE2', Math.abs(res.energy_hartree - ref.energy_hartree).toExponential(2), 'dE1', Math.abs(res.energy_gfn1 - ref.energy_gfn1).toExponential(2));
      expect(Object.keys(res).sort()).toEqual([...Object.keys(ref), 'engine'].sort());
    });
  }

  it('the restrained perturbed case really restrains (restraint energy at the end > 0)', () => {
    const g = golden<any>('tb/gfnts_da_endo_ts_pert_restr.json');
    expect(g.frames[g.frames.length - 1].restraint_ev).toBeGreaterThan(0.01);
  });

  it('reports timings', () => {
    // informational: printed by the runner
    console.log('gfnts wall ms', JSON.stringify(Object.fromEntries(Object.entries(timings).map(([k, v]) => [k, Math.round(v)]))));
  });
});

describe('restraints and ts_length', () => {
  it('ts_length: a C-C half bond between sp2 carbons is near the ts20 median (2.22 A)', () => {
    expect(Math.abs(tsLength({ el: 'C', orders: [2] }, { el: 'C', orders: [2] }) - 2.221)).toBeLessThan(0.01);
  });

  it('analytic forces match finite differences of the restraint energy (distance, angle, dihedral)', () => {
    const x = Float64Array.from([0, 0, 0, 1.4, 0.2, 0, 2.1, 1.3, 0.3, 3.4, 1.5, 1.1]);
    const rs = [
      { kind: 'distance', atoms: [0, 2], target: 2.0, k: 7 },
      { kind: 'angle', atoms: [0, 1, 2], target: 100, k: 5 },
      { kind: 'dihedral', atoms: [0, 1, 2, 3], target: 40, k: 5 },
    ].map(restraintFromJSON);
    for (const r of rs) {
      const { f } = restraintEnergyForces([r], x);
      const h = 1e-5;
      for (let k = 0; k < x.length; k++) {
        const xp = Float64Array.from(x), xm = Float64Array.from(x);
        xp[k] += h;
        xm[k] -= h;
        const fd = -(restraintEnergyForces([r], xp).e - restraintEnergyForces([r], xm).e) / (2 * h);
        expect(Math.abs(fd - f[k])).toBeLessThan(2e-5);
      }
    }
    expect(Math.abs(dihedral(x, 0, 1, 2, 3))).toBeGreaterThan(0);
  });

  it('frozen atoms do not move', () => {
    const g = golden<any>('tb/gfnts_da_endo_ts_pert.json');
    const mol = g.molecule as MolJSON;
    const tb = new TB(mol.atoms.map((a) => zOf(a.el)), { charge: 0, method: 'GFN1-xTB' });
    const x0 = Float64Array.from(mol.atoms.flatMap((a) => [a.x, a.y, a.z]));
    const { x } = fireLbfgs(new Potential(tb, []), x0, { frozen: [0, 3], maxSteps: 5 });
    for (const a of [0, 3]) for (let c = 0; c < 3; c++) expect(x[3 * a + c]).toBe(x0[3 * a + c]);
    expect(maxAbsDiff(x, x0)).toBeGreaterThan(1e-3);
    tb.dispose();
  });

  it('a missing charge throws', () => {
    const g = golden<any>('tb/gfnts_da_endo_ts.json');
    const { charge: _c, ...m } = g.molecule;
    expect(() => gfnts(m as MolJSON, null, () => {})).toThrow(/charge is required/);
  });
});
