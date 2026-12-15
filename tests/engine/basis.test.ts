import { describe, expect, it } from 'vitest';
import { golden, loadBases } from '../helpers/golden';
import { aoValues, aoMatrix, csrMatVec, gridAround, gridPoints, moOnGrid, moOnGridFast, type Grid } from '../../app/src/engine/basis';
import { nao, shellsFor } from '../../app/src/engine/shells';
import type { BasisLevel } from '../../app/src/engine/types';

loadBases();
const cases = golden<Record<string, any>>('cases.json');
const mol = (n: string) => ({
  z: cases[n].atoms.map((a: any) => ({ H: 1, C: 6, N: 7, O: 8 } as any)[a.el]) as number[],
  xyz: cases[n].atoms.map((a: any) => [a.x, a.y, a.z]) as number[][],
});

function f64(b64: string): Float64Array {
  const b = Buffer.from(b64, 'base64');
  return new Float64Array(b.buffer.slice(b.byteOffset, b.byteOffset + b.byteLength));
}
function f32(b64: string): Float32Array {
  const b = Buffer.from(b64, 'base64');
  return new Float32Array(b.buffer.slice(b.byteOffset, b.byteOffset + b.byteLength));
}
const maxAbs = (a: ArrayLike<number>) => { let m = 0; for (let i = 0; i < a.length; i++) m = Math.max(m, Math.abs(a[i])); return m; };
function maxDiff(a: ArrayLike<number>, b: ArrayLike<number>) {
  expect(a.length).toBe(b.length);
  let d = 0;
  for (let i = 0; i < a.length; i++) d = Math.max(d, Math.abs(a[i] - b[i]));
  return d;
}

describe('shells.ts vs basis.shells_for', () => {
  const g = golden<Record<string, [number, number[], number[]][]>>('basis/shells.json');
  for (const key of Object.keys(g)) {
    it(`normalised shells ${key}`, () => {
      const [lv, z] = key.split(':').map(Number);
      const sh = shellsFor(z, lv as BasisLevel);
      expect(sh.length).toBe(g[key].length);
      sh.forEach((s, i) => {
        expect(s.l).toBe(g[key][i][0]);
        expect(maxDiff(s.exps, g[key][i][1])).toBeLessThan(1e-12 * maxAbs(g[key][i][1]));
        expect(maxDiff(s.coefs, g[key][i][2])).toBeLessThan(1e-12);
      });
    });
  }
});

describe('aoValues', () => {
  const g = golden<Record<string, any>>('basis/ao_values.json');
  for (const key of Object.keys(g)) {
    it(`matches basis.ao_values ${key}`, () => {
      const [cname, lv] = key.split(':');
      const { z, xyz } = mol(cname);
      const pts = Float64Array.from(g[key].points);
      const A = aoValues(z, xyz, pts, Number(lv) as BasisLevel);
      expect(A.m).toBe(g[key].nao);
      expect(A.m).toBe(nao(z, Number(lv) as BasisLevel));
      const ref = f64(g[key].values);
      expect(maxDiff(A.a, ref)).toBeLessThan(1e-10 * maxAbs(ref));
    });
  }
});

describe('gridAround / gridPoints', () => {
  const g = golden<Record<string, any>>('basis/grids.json');
  for (const name of Object.keys(g)) {
    for (const [tag, opts] of [['default', {}], ['live', { pad: 5.0, maxPoints: 72 }]] as const) {
      it(`${name} ${tag}`, () => {
        const gr = gridAround(mol(name).xyz, opts);
        expect(gr.shape).toEqual(g[name][tag].shape);
        expect(gr.spacing).toBeCloseTo(g[name][tag].spacing, 12);
        for (let k = 0; k < 3; k++) expect(gr.origin[k]).toBeCloseTo(g[name][tag].origin[k], 10);
      });
    }
  }
  it('gridPoints is C order (z fastest)', () => {
    const gr: Grid = { origin: Float64Array.of(1, 2, 3), spacing: 0.5, shape: [2, 3, 4] };
    const p = gridPoints(gr);
    expect(p.length).toBe(72);
    expect(Array.from(p.subarray(0, 6))).toEqual([1, 2, 3, 1, 2, 3.5]);
    const idx = (1 * 3 + 2) * 4 + 3;
    expect(Array.from(p.subarray(3 * idx, 3 * idx + 3))).toEqual([1.5, 3, 4.5]);
  });
});

describe('MO on grid', () => {
  for (const name of ['water_gfn2', 'butadiene_gfn1', 'butadiene_gfn2']) {
    const g = golden<any>(`basis/mo_${name}.json`);
    const { z, xyz } = mol(g.case);
    const grid: Grid = { origin: Float64Array.from(g.grid.origin), spacing: g.grid.spacing, shape: g.grid.shape };
    const c = Float64Array.from(g.c);
    const lv = g.level as BasisLevel;
    it(`${name}: dense mo_on_grid`, () => {
      const ref = f64(g.dense);
      expect(maxDiff(moOnGrid(z, xyz, c, grid, lv), ref)).toBeLessThan(1e-10 * maxAbs(ref));
    });
    it(`${name}: fast mo_on_grid_fast`, () => {
      const ref = f64(g.fast);
      expect(maxDiff(moOnGridFast(z, xyz, c, grid, lv), ref)).toBeLessThan(1e-10 * maxAbs(ref));
    });
    it(`${name}: fast agrees with dense to the cutoff`, () => {
      expect(maxDiff(moOnGridFast(z, xyz, c, grid, lv), f64(g.dense))).toBeLessThan(2e-3 * maxAbs(f64(g.dense)));
    });
    it(`${name}: sparse A @ c`, () => {
      const A = aoMatrix(z, xyz, grid, lv);
      expect(A.nrows).toBe(g.A.nrows);
      expect(A.ncols).toBe(g.A.ncols);
      expect(Math.abs(A.val.length - g.A.nnz)).toBeLessThanOrEqual(Math.ceil(1e-4 * g.A.nnz)); // float32 threshold ties
      const ref = f32(g.ac);
      expect(maxDiff(csrMatVec(A, c), ref)).toBeLessThan(1e-6 * maxAbs(ref) * 5);
      // columns sorted within each row
      for (let r = 0; r < A.nrows; r += 97) for (let p = A.rowPtr[r] + 1; p < A.rowPtr[r + 1]; p++) expect(A.col[p]).toBeGreaterThan(A.col[p - 1]);
    });
  }
});

describe('performance (UI grid: pad 5, spacing 0.3, max 72)', () => {
  it('moOnGridFast on michael_ts is fast and consistent with the sparse matrix', () => {
    const { z, xyz } = mol('michael_ts');
    expect(z.length).toBe(37);
    const grid = gridAround(xyz, { pad: 5.0, maxPoints: 72 });
    const n = nao(z, 2);
    const c = new Float64Array(n);
    for (let i = 0; i < n; i++) c[i] = Math.sin(1.3 * i + 0.4) * 0.5;
    moOnGridFast(z, xyz, c, grid, 2); // warm-up
    const t0 = performance.now();
    const v = moOnGridFast(z, xyz, c, grid, 2);
    const ms = performance.now() - t0;
    console.log(`moOnGridFast michael_ts ${grid.shape.join('x')} grid: ${ms.toFixed(0)} ms`);
    expect(ms).toBeLessThan(300);
    const A = aoMatrix(z, xyz, grid, 2);
    const w = csrMatVec(A, c);
    // fast uses the true |c| box, A uses cref = 2: both within the cutoff of each other
    expect(maxDiff(v, w)).toBeLessThan(2e-3 * maxAbs(v));
  });
});
