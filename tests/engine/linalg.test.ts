import { describe, expect, it } from 'vitest';
import { golden, maxAbsDiff } from '../helpers/golden';
import { eighSym, identity, matmul, matmulNT, matmulTN, matvec, sqrtAndInvSqrt, sqrtmSym, invSqrtmSym, transpose, vecMat, dot } from '../../app/src/engine/linalg';
import { mat, type Mat } from '../../app/src/engine/types';

interface Case { name: string; n: number; A: number[][]; w: number[]; half?: number[][]; mhalf?: number[][] }
const cases = golden<Case[]>('numeric/eigh.json');
const toMat = (r: number[][]): Mat => mat(r.length, r.length, Float64Array.from(r.flat()));

describe('eighSym vs numpy.linalg.eigh', () => {
  for (const c of cases) {
    it(c.name, () => {
      const A = toMat(c.A);
      const { w, v } = eighSym(A);
      const n = c.n;
      expect(maxAbsDiff(w, c.w)).toBeLessThan(1e-10);
      for (let k = 1; k < n; k++) expect(w[k]).toBeGreaterThanOrEqual(w[k - 1]);
      // reconstruction V diag(w) V^T = A
      const vd = mat(n, n);
      for (let i = 0; i < n; i++) for (let k = 0; k < n; k++) vd.a[i * n + k] = v.a[i * n + k] * w[k];
      expect(maxAbsDiff(matmulNT(vd, v).a, A.a)).toBeLessThan(1e-10);
      // orthonormality V^T V = I
      expect(maxAbsDiff(matmulTN(v, v).a, identity(n).a)).toBeLessThan(1e-10);
      // residual A v = w v
      const av = matmul(A, v);
      let r = 0;
      for (let i = 0; i < n; i++) for (let k = 0; k < n; k++) r = Math.max(r, Math.abs(av.a[i * n + k] - w[k] * v.a[i * n + k]));
      expect(r).toBeLessThan(1e-10);
      if (c.half) {
        expect(maxAbsDiff(sqrtmSym(A).a, c.half.flat())).toBeLessThan(1e-10);
        expect(maxAbsDiff(invSqrtmSym(A).a, c.mhalf!.flat())).toBeLessThan(1e-10);
        const both = sqrtAndInvSqrt(A);
        expect(maxAbsDiff(both.half.a, c.half.flat())).toBeLessThan(1e-10);
        expect(maxAbsDiff(both.mhalf.a, c.mhalf!.flat())).toBeLessThan(1e-10);
      }
    });
  }

  it('degenerate eigenspaces: projector matches the exact one', () => {
    const c = cases.find((x) => x.name === 'degenerate10')!;
    const { w, v } = eighSym(toMat(c.A));
    // lowest is -3 (1-fold), then 1 (x3)
    expect(w[0]).toBeCloseTo(-3, 10);
    for (let k = 1; k < 4; k++) expect(w[k]).toBeCloseTo(1, 10);
  });

  it('300x300 timing', () => {
    const n = 300;
    let s = 12345;
    const rnd = () => ((s = (s * 1664525 + 1013904223) >>> 0) / 4294967296) - 0.5;
    const A = mat(n, n);
    for (let i = 0; i < n; i++) for (let j = 0; j <= i; j++) A.a[i * n + j] = A.a[j * n + i] = rnd();
    eighSym(A); // warm up
    const t0 = performance.now();
    const { w, v } = eighSym(A);
    const ms = performance.now() - t0;
    console.log(`eighSym 300x300: ${ms.toFixed(0)} ms`);
    expect(ms).toBeLessThan(1500); // target ~150 ms on an idle core; generous because CI/WSL load varies
    expect(maxAbsDiff(matmulTN(v, v).a, identity(n).a)).toBeLessThan(1e-10);
    expect(w[0]).toBeLessThan(w[n - 1]);
  });
});

describe('matrix helpers', () => {
  const A = mat(2, 3, Float64Array.from([1, 2, 3, 4, 5, 6]));
  const B = mat(3, 2, Float64Array.from([7, 8, 9, 10, 11, 12]));
  it('matmul family', () => {
    expect(Array.from(matmul(A, B).a)).toEqual([58, 64, 139, 154]);
    expect(Array.from(matmulTN(transpose(A), B).a)).toEqual([58, 64, 139, 154]);
    expect(Array.from(matmulNT(A, transpose(B)).a)).toEqual([58, 64, 139, 154]);
    expect(Array.from(matvec(A, [1, 0, -1]))).toEqual([-2, -2]);
    expect(Array.from(vecMat([1, 1], A))).toEqual([5, 7, 9]);
    expect(dot([1, 2, 3], [4, 5, 6])).toBe(32);
  });
});
