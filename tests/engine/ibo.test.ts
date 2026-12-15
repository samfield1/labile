import { describe, expect, it } from 'vitest';
import { golden, maxAbsDiff } from '../helpers/golden';
import { mat, type BasisLevel, type Mat } from '../../app/src/engine/types';
import { orthBasis, fockOrth, ibos, iboLabel, bondOrbitals, e2, lowdinShares } from '../../app/src/engine/ibo';

const CASES = ['formamide_gfn2', 'formamide_gfn1', 'butadiene_gfn2', 'allyl_gfn2', 'da_endo_ts_gfn2', 'michael_ts_gfn2'];

const M = (n: number, m: number, a: number[]): Mat => mat(n, m, Float64Array.from(a));

function setup(g: any) {
  const lv: BasisLevel = g.method.startsWith('GFN1') ? 1 : 2;
  const S = M(g.n, g.n, g.S);
  const C = M(g.n, g.n, g.C_mo);
  const nocc = g.nocc;
  const cOcc = mat(g.n, nocc);
  g.c_occ_cols.forEach((col: number, k: number) => { for (let i = 0; i < g.n; i++) cOcc.a[i * nocc + k] = C.a[i * g.n + col]; });
  return { lv, S, C, cOcc, nocc };
}

/** max |a - b| over columns, allowing a per-column sign flip */
function colDiff(A: Mat, ref: number[], n: number, m: number): number {
  let worst = 0;
  for (let k = 0; k < m; k++) {
    let p = 0, mi = 0;
    for (let i = 0; i < n; i++) {
      p = Math.max(p, Math.abs(A.a[i * m + k] - ref[i * m + k]));
      mi = Math.max(mi, Math.abs(A.a[i * m + k] + ref[i * m + k]));
    }
    worst = Math.max(worst, Math.min(p, mi));
  }
  return worst;
}

function vecDiff(a: ArrayLike<number>, b: ArrayLike<number>): number {
  return Math.min(maxAbsDiff(a, b), maxAbsDiff(Array.from(a as any, (v: any) => -v), b));
}

describe('ibo: against integrals.py', () => {
  for (const name of CASES) {
    const g = golden(`ibo/${name}.json`);
    describe(name, () => {
      const { lv, S, C, cOcc, nocc } = setup(g);
      const ob = orthBasis(S, g.numbers, lv);
      const res = ibos(S, g.numbers, lv, cOcc);

      it('S^(+-1/2) and aoatom', () => {
        expect(maxAbsDiff(ob.sHalf.a, g.sHalf)).toBeLessThan(1e-10);
        expect(maxAbsDiff(ob.sMhalf.a, g.sMhalf)).toBeLessThan(1e-10);
        expect(Array.from(ob.aoatom)).toEqual(g.aoatom);
      });
      it('orthogonal Fock', () => {
        const F = fockOrth(ob.sHalf, C, Float64Array.from(g.eps));
        expect(maxAbsDiff(F.a, g.F)).toBeLessThan(1e-10);
      });
      it('IBO coefficients (column order and sign) and charges', () => {
        expect(res.q.n).toBe(nocc);
        expect(maxAbsDiff(res.q.a, g.ibo_q)).toBeLessThan(1e-6);
        expect(colDiff(res.C, g.ibo_C, g.n, nocc)).toBeLessThan(1e-6);
        // charges of each IBO sum to 1 (orthonormal, normalised)
        for (let k = 0; k < nocc; k++) {
          let s = 0;
          for (let a = 0; a < g.numbers.length; a++) s += res.q.a[k * g.numbers.length + a];
          expect(s).toBeCloseTo(1, 8);
        }
      });
      it('labels are identical', () => {
        const nat = g.numbers.length;
        const labels = Array.from({ length: nocc }, (_, k) => iboLabel(res.q.a.subarray(k * nat, (k + 1) * nat), g.symbols));
        expect(labels).toEqual(g.labels);
      });
      for (const [key, v] of Object.entries<any>(g.bond_orbitals)) {
        it(`bond orbitals ${key} ${JSON.stringify(v.atoms)}`, () => {
          const bos = bondOrbitals(g.numbers, lv, res.C, res.q, v.atoms, ob.sHalf, ob.aoatom);
          expect(bos.map((b) => [b.kind, b.ibo, b.atoms, b.pol])).toEqual(v.orbitals.map((b: any) => [b.kind, b.ibo, b.atoms, b.pol]));
          bos.forEach((b, k) => {
            const r = v.orbitals[k];
            // x and xs flip together with the IBO sign
            const flip = maxAbsDiff(b.x, r.x) <= maxAbsDiff(Array.from(b.x, (u) => -u), r.x) ? 1 : -1;
            expect(maxAbsDiff(b.x.map((u) => u * flip), r.x)).toBeLessThan(1e-6);
            if (r.xs === null) expect(b.xs).toBeNull();
            else expect(maxAbsDiff(b.xs!.map((u) => u * flip), r.xs)).toBeLessThan(1e-6);
          });
        });
        it(`E(2) ${key}`, () => {
          const F = M(g.n, g.n, g.F);
          for (const r of v.e2) {
            const got = e2(F, r.xd, r.xa);
            expect(Math.abs(got.F_da - r.F_da)).toBeLessThan(1e-10);
            expect(Math.abs(got.e_donor - r.e_donor)).toBeLessThan(1e-10);
            expect(Math.abs(got.e_acceptor - r.e_acceptor)).toBeLessThan(1e-10);
            if (r.E2 === null) expect(got.E2).toBeNaN();
            else expect(Math.abs(got.E2 - r.E2) / Math.max(Math.abs(r.E2), 1e-12)).toBeLessThan(1e-6);
          }
        });
      }
      it('Lowdin shares', () => {
        for (const [k, ref] of Object.entries<any>(g.lowdin)) {
          const c = new Float64Array(g.n);
          for (let i = 0; i < g.n; i++) c[i] = C.a[i * g.n + Number(k)];
          const got = lowdinShares(S, g.numbers, lv, c);
          expect(maxAbsDiff(got, ref)).toBeLessThan(1e-10);
          expect(Array.from(got).reduce((p, q) => p + q, 0)).toBeCloseTo(1, 12);
        }
      });
    });
  }

  it('e2 returns NaN for a non-positive gap and iboLabel diffuse/3c forms', () => {
    const F = M(2, 2, [1, 0, 0, 1]);
    expect(e2(F, [1, 0], [0, 1]).E2).toBeNaN();
    expect(iboLabel([0.5, 0.2, 0.0], ['C', 'N', 'O'])).toBe('C1–N2 bond');
    expect(iboLabel([0.5, 0.0, 0.0], ['C', 'N', 'O'])).toBe('C1 (diffuse)');
    expect(iboLabel([0.9, 0.0, 0.0], ['C', 'N', 'O'])).toBe('C1 lone pair');
    expect(iboLabel([0.4, 0.3, 0.2], ['C', 'N', 'O'])).toBe('C1–N2–O3 3c');
  });

  it.each(['da_endo_ts_gfn2', 'michael_ts_gfn2'])('timing: ibos on %s', (name) => {
    const g = golden(`ibo/${name}.json`);
    const { lv, S, cOcc } = setup(g);
    const t = performance.now();
    ibos(S, g.numbers, lv, cOcc);
    console.log(`ibos ${name} (${g.n} AOs, ${g.nocc} IBOs): ${(performance.now() - t).toFixed(1)} ms`);
  });
});
