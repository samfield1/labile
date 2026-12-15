// engine/session.ts against live.py: tracking by exact cross-geometry overlap through a HOMO /
// HOMO-1 swap (butadiene twist, GFN1), IBO:k and ANTI:k re-tracking (da_endo_ts, GFN2), the
// unchanged-geometry early return, the jump reset, labels, and the IPEA1 proxy fallback.
// Tracked coefficient vectors are compared INCLUDING sign: phase alignment is the point.
import { beforeAll, describe, expect, it } from 'vitest';
import { golden } from '../helpers/golden';
import { loadTblite } from '../../app/src/engine/tblite';
import { Session, indexForLabel, orbitalLabel, orbitalTable, atomContributions } from '../../app/src/engine/session';
import type { MolJSON } from '../../app/src/engine/types';

beforeAll(async () => {
  await loadTblite();
});

function vecDiff(a: ArrayLike<number>, b: ArrayLike<number>): number {
  let d = 0;
  for (let i = 0; i < a.length; i++) d = Math.max(d, Math.abs(a[i] - b[i]));
  return d;
}

describe('tracking vs live.py', () => {
  it('butadiene twist: HOMO follows the orbital through the swap with the phase pinned', () => {
    const g = golden<any>('endpoints/track_butadiene_gfn1.json');
    const s = new Session();
    const seen: string[] = [];
    for (const fr of g.frames) {
      s.compute(fr.molecule, 'GFN1-xTB');
      for (const st of fr.steps) {
        const label = st.body.label;
        const t = s.resolve(label);
        const want = st.tracked;
        expect(t.index, `${fr.angle} ${label} index`).toBe(want.index);
        expect(Math.abs(t.overlap - want.overlap)).toBeLessThan(1e-9);
        expect(vecDiff(t.coeffs, want.coeffs), `${fr.angle} ${label} coefficients (sign included)`).toBeLessThan(1e-6);
        expect(s.overlapKind).toBe(want.kind);
        seen.push(`${label}:${s.orbitalInfo(label, t).now_called}`);
      }
    }
    // the index change commitment 2 is about: "HOMO" is HOMO-1 after 90 degrees, and LUMO is LUMO+1
    expect(seen).toContain('HOMO:HOMO');
    expect(seen).toContain('HOMO:HOMO-1');
    expect(seen).toContain('LUMO:LUMO+1');
  });

  it('IBO:k and ANTI:k re-tracked over small steps (da_endo_ts GFN2)', () => {
    const g = golden<any>('endpoints/track_ibo_da_gfn2.json');
    const s = new Session();
    for (const fr of g.frames) {
      s.compute(fr.molecule, 'GFN2-xTB');
      for (const st of fr.steps) {
        const t = s.resolve(st.body.label);
        const want = st.tracked;
        expect(t.index, `${fr.scale} ${st.body.label}`).toBe(want.index);
        expect(Math.abs(t.overlap - want.overlap)).toBeLessThan(1e-4);
        expect(vecDiff(t.coeffs, want.coeffs)).toBeLessThan(1e-4); // IBO localisation stops at a loose gradient threshold, so tiny wavefunction differences move it ~1e-5
      }
    }
    expect(s.tracked.size).toBe(3);
  });
});

describe('compute: same / jumped logic', () => {
  const g = golden<any>('cases.json');
  const bd: MolJSON = g.butadiene;

  it('an unchanged geometry returns the same result object and keeps tracking', () => {
    const s = new Session();
    const r1 = s.compute(bd, 'GFN1-xTB');
    const t = s.resolve('HOMO');
    const ib = s.ibos();
    const r2 = s.compute(JSON.parse(JSON.stringify(bd)), 'GFN1-xTB');
    expect(r2).toBe(r1);
    expect(s.resolve('HOMO')).toBe(t);
    expect(s.ibos()).toBe(ib);
  });

  it('a new method or a move beyond 1.5 A clears tracking; a small move keeps it', () => {
    const s = new Session();
    s.compute(bd, 'GFN1-xTB');
    s.resolve('HOMO');
    const moved = (dx: number): MolJSON => ({ ...bd, atoms: bd.atoms.map((a, i) => (i === 0 ? { ...a, x: a.x + dx } : a)) });
    s.compute(moved(0.05), 'GFN1-xTB');
    expect(s.tracked.has('HOMO')).toBe(true);
    expect(s.tracked.get('HOMO')!.overlap).toBeGreaterThan(0.9);
    s.compute(moved(2.0), 'GFN1-xTB');
    expect(s.tracked.size).toBe(0);
    s.resolve('HOMO');
    s.compute(moved(2.0), 'GFN2-xTB');
    expect(s.tracked.size).toBe(0);
  });

  it('IBOs are recomputed after a method change at the same geometry (live.py kept stale ones)', () => {
    const s = new Session();
    s.compute(bd, 'GFN1-xTB');
    const a = s.ibos();
    s.compute(bd, 'GFN2-xTB');
    const b = s.ibos();
    expect(b).not.toBe(a);
    expect(b.C.n).toBe(s.result!.coefficients.n);
  });

  it('IPEA1: computes, tracks by the coefficient proxy and says so', () => {
    const s = new Session();
    const w: MolJSON = g.water;
    s.compute(w, 'IPEA1-xTB');
    s.resolve('HOMO');
    s.compute({ ...w, atoms: w.atoms.map((a, i) => (i === 1 ? { ...a, y: a.y + 0.03 } : a)) }, 'IPEA1-xTB');
    expect(s.overlapKind).toBe('proxy');
    expect(s.tracked.get('HOMO')!.overlap).toBeGreaterThan(0.9);
  });

  it('resolve before any calculation raises', () => {
    expect(() => new Session().resolve('HOMO')).toThrow('no calculation yet');
  });
});

describe('labels and tables', () => {
  const g = golden<any>('cases.json');
  const s = new Session();
  let r: any;
  beforeAll(() => {
    r = s.compute(g.formamide, 'GFN2-xTB');
  });

  it('HOMO / LUMO / HOMO-n / LUMO+n / #n', () => {
    expect(indexForLabel(r, 'homo')).toBe(8);
    expect(indexForLabel(r, 'LUMO')).toBe(9);
    expect(indexForLabel(r, 'HOMO-2')).toBe(6);
    expect(indexForLabel(r, ' LUMO+3 ')).toBe(12);
    expect(indexForLabel(r, '#4')).toBe(4);
    expect(() => indexForLabel(r, 'FOO')).toThrow("unknown orbital label 'FOO'");
    expect([6, 8, 9, 12].map((k) => orbitalLabel(r, k))).toEqual(['HOMO-2', 'HOMO', 'LUMO', 'LUMO+3']);
    expect(() => s.resolve('#99')).toThrow(/outside/);
  });

  it('orbital_table window and atom contributions', () => {
    const t = orbitalTable(r, 3);
    expect(t.map((x) => x.label)).toEqual(['HOMO-2', 'HOMO-1', 'HOMO', 'LUMO', 'LUMO+1', 'LUMO+2']);
    const f = golden<any>('endpoints/formamide_gfn2.json').steps.find((x: any) => x.path === '/api/orbital' && x.body.label === 'HOMO').response;
    const numbers = g.formamide.atoms.map((a: any) => ['X', 'H', 'He', 'Li', 'Be', 'B', 'C', 'N', 'O'].indexOf(a.el));
    const share = atomContributions(r, numbers, 8, 2);
    expect(share.reduce((p, v) => p + v, 0)).toBeCloseTo(1, 3);
    for (let i = 0; i < share.length; i++) expect(Math.abs(share[i] - f.atom_share[i])).toBeLessThan(1.01e-4);
  });

  it('bond orbitals of a bond and of an atom; donor to acceptor', () => {
    const o = s.bondOrbitals([1, 2]);
    expect(o.map((x) => x.name)).toEqual(['σ(C2–O3)', 'σ*(C2–O3)', 'π(C2–O3)', 'π*(C2–O3)']);
    expect(s.bondOrbitals([2]).filter((x) => x.kind === 'n').length).toBe(2);
    const da = s.donorAcceptor('IBO:7', 'ANTI:5'); // N lone pair -> C=O pi*
    expect(da.E2_kcal).toBeGreaterThan(100);
    expect(da.method).toContain('GFN2-xTB');
    expect(() => s.resolve('ANTI:0')).toThrow(/not a two-centre bond/);
  });
});
