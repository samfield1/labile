import { describe, expect, it } from 'vitest';
import { golden, maxAbsDiff } from '../helpers/golden';
import { overlap, crossOverlap, overlapBetween } from '../../app/src/engine/overlap';
import { shellsFor } from '../../app/src/engine/shells';
import type { BasisLevel } from '../../app/src/engine/types';

const TOL = 1e-10;

describe('overlap: same geometry vs PySCF', () => {
  for (const lv of [1, 2] as const) {
    const g = golden(`overlap/same_gfn${lv}.json`);
    for (const [name, c] of Object.entries<any>(g.cases)) {
      it(`${name} GFN${lv} (${c.n} AOs)`, () => {
        const S = overlap(c.numbers, c.coords, lv);
        expect(S.n).toBe(c.n);
        expect(maxAbsDiff(S.a, c.S)).toBeLessThan(TOL);
      });
    }
  }
  it('is symmetric with unit diagonal, and overlapBetween agrees with overlap', () => {
    const c = golden('overlap/same_gfn2.json').cases.da_endo_ts;
    const S = overlap(c.numbers, c.coords, 2);
    const B = overlapBetween(c.numbers, c.coords, c.numbers, c.coords, 2);
    expect(maxAbsDiff(S.a, B.a)).toBeLessThan(1e-14);
    for (let i = 0; i < S.n; i++) {
      expect(Math.abs(S.a[i * S.n + i] - 1)).toBeLessThan(1e-12);
      for (let j = 0; j < i; j++) expect(S.a[i * S.n + j]).toBe(S.a[j * S.n + i]);
    }
  });
});

describe('overlap: cross geometry vs PySCF', () => {
  const g = golden('overlap/cross.json');
  for (const [name, c] of Object.entries<any>(g.cases)) {
    it(name, () => {
      const S = crossOverlap(c.numbers, c.coordsA, c.coordsB, 2);
      expect(maxAbsDiff(S.a, c.S)).toBeLessThan(TOL);
    });
  }
});

describe('overlap: d shells vs PySCF', () => {
  const g = golden('overlap/dshell.json');
  for (const [name, c] of Object.entries<any>(g.cases)) {
    for (const lv of [1, 2] as const) {
      if (!c[`S${lv}`]) continue;
      it(`${name} GFN${lv}`, () => {
        const hasD = c.numbers.some((z: number) => shellsFor(z, lv as BasisLevel).some((s) => s.l === 2));
        expect(hasD).toBe(true);
        const S = overlap(c.numbers, c.coords, lv);
        const d = maxAbsDiff(S.a, c[`S${lv}`]); console.log(name, lv, 'maxdiff', d); expect(d).toBeLessThan(TOL);
        for (let i = 0; i < S.n; i++) expect(Math.abs(S.a[i * S.n + i] - 1)).toBeLessThan(1e-12);
      });
    }
  }
});

describe('overlap: limits and speed', () => {
  it('michael_ts < 30 ms and 100 atoms < 200 ms (warm)', () => {
    const c = golden('overlap/same_gfn2.json').cases.michael_ts;
    overlap(c.numbers, c.coords, 2);
    let t = performance.now();
    overlap(c.numbers, c.coords, 2);
    const t1 = performance.now() - t;
    const nums: number[] = [], xyz: number[][] = [];
    for (let k = 0; k < 4; k++) c.numbers.forEach((z: number, i: number) => { if (nums.length < 100) { nums.push(z); xyz.push([c.coords[i][0] + 12 * k, c.coords[i][1], c.coords[i][2]]); } });
    t = performance.now();
    overlap(nums, xyz, 2);
    const t2 = performance.now() - t;
    console.log(`overlap timings: michael_ts ${t1.toFixed(1)} ms, ${nums.length} atoms ${t2.toFixed(1)} ms`);
    expect(t1).toBeLessThan(30);
    expect(t2).toBeLessThan(200);
  });
});
