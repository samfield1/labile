// Live orbital session: port of src/labile/live.py (desktop reference), one Session per client.
//
// It remembers the previous frame's orbitals so "HOMO" on the screen is the same orbital frame to
// frame (commitment 2): identity by maximum overlap, sign by phase alignment, never by index. The
// overlap is EXACT: <psi_old(R_old)|psi_new(R_new)> through the cross-geometry AO overlap
// (overlap.crossOverlap). Only if that throws (IPEA1-xTB has no exported basis) does it fall back
// to the normalised coefficient cosine, and `overlapKind` says "proxy". A jump larger than
// RETRACK_ANGSTROM resets tracking to the index.
//
// Differences from live.py, all deliberate:
//  * the basis level is passed explicitly (levelOf(session method)), there is no context variable;
//  * cross_overlap/overlap come from overlap.ts, which orders transition-metal shells correctly
//    (the Python reference scrambles Sc-Cu, Y-Ag, La-Au; see docs/TS-REWRITE.md Decisions);
//  * an orbital label outside the orbital list throws instead of wrapping around (numpy negative
//    indexing would have silently returned HOMO-n from the other end of the spectrum);
//  * the overlap S, S^(1/2), S^(-1/2) of the current geometry are cached once and shared by the
//    IBO, bond-orbital and Fock code (live.py rebuilt S in each).

import { HARTREE_TO_EV, HARTREE_TO_KCAL, symbolOf } from './elements';
import { bondOrbitals as bondOrbitalsOf, e2, fockOrth, ibos as ibosOf, orthBasis, type BondOrbital } from './ibo';
import { dot, matvec, vecMat } from './linalg';
import { crossOverlap, overlap } from './overlap';
import { levelOf, shellsFor } from './shells';
import { homo as homoOf, npRound, singlepoint } from './tblite';
import type { BasisLevel, Mat, Method, MolJSON, TBResult } from './types';
import { mat } from './types';
import { zOf } from './elements';

export const RETRACK_ANGSTROM = 1.5;

export interface Tracked {
  label: string; // what the user asked for: "HOMO", "LUMO+1", "#12", "IBO:3", "ANTI:7"
  index: number; // where it is now (IBO/ANTI index for those labels)
  coeffs: Float64Array; // phase-aligned AO coefficients now, tblite AO order
  overlap: number;
}

type Coords = number[][];

interface IboCache {
  coords: Coords;
  result: TBResult; // the wavefunction these IBOs localise (live.py keyed on coordinates alone and
  //                   kept stale IBOs after a method or solvent change at the same geometry)
  C: Mat; // nao x nocc, tblite AO basis
  q: Mat; // nocc x natom IAO charges
}

interface BasisCache {
  coords: Coords;
  key: string; // basis level + composition
  S: Mat;
  sHalf: Mat;
  sMhalf: Mat;
  aoatom: Int32Array;
}

interface OrthCache extends BasisCache {
  F: Mat; // Fock matrix in the Lowdin-orthogonalised basis
  result: TBResult;
}

export interface BondOrbitalRow {
  label: string;
  name: string;
  kind: string;
  occupied: boolean;
  energy_ev: number;
  pol: number[];
  atoms: number[];
}

const sameCoords = (a: Coords, b: Coords): boolean => {
  if (a.length !== b.length) return false;
  for (let i = 0; i < a.length; i++) for (let k = 0; k < 3; k++) if (a[i][k] !== b[i][k]) return false;
  return true;
};

const maxAbsDiff = (a: Coords, b: Coords): number => {
  let d = 0;
  for (let i = 0; i < a.length; i++) for (let k = 0; k < 3; k++) d = Math.max(d, Math.abs(a[i][k] - b[i][k]));
  return d;
};

/** np.argmax: first index of the largest value. */
function argmax(v: ArrayLike<number>): number {
  let j = 0;
  for (let i = 1; i < v.length; i++) if (v[i] > v[j]) j = i;
  return j;
}

/** np.argsort(-q) (stable; numpy's default sort is not, but ties between IAO charges do not occur). */
function argsortDesc(q: ArrayLike<number>): number[] {
  return Array.from({ length: q.length }, (_, i) => i).sort((a, b) => q[b] - q[a] || a - b);
}

/** Column j of a Mat as a fresh vector. */
function column(M: Mat, j: number): Float64Array {
  const out = new Float64Array(M.n);
  for (let i = 0; i < M.n; i++) out[i] = M.a[i * M.m + j];
  return out;
}

/** Columns of C whose occupation exceeds 0.5 (live.py: includes a singly occupied orbital as if
 *  doubly occupied, since tblite returns one set of spatial orbitals with spin-summed occupations). */
function occupiedBlock(r: TBResult): Mat {
  const cols: number[] = [];
  for (let k = 0; k < r.occupations.length; k++) if (r.occupations[k] > 0.5) cols.push(k);
  const out = mat(r.coefficients.n, cols.length);
  cols.forEach((c, k) => {
    for (let i = 0; i < out.n; i++) out.a[i * out.m + k] = r.coefficients.a[i * r.coefficients.m + c];
  });
  return out;
}

function flipToLargestPositive(c: Float64Array): Float64Array {
  if (c[argmax(c.map(Math.abs))] < 0) for (let i = 0; i < c.length; i++) c[i] = -c[i];
  return c;
}

export class Session {
  numbers: number[] | null = null;
  charge = 0;
  mult = 1;
  method: Method = 'GFN1-xTB';
  coords: Coords | null = null;
  result: TBResult | null = null;
  tracked = new Map<string, Tracked>();
  overlapKind: 'exact' | 'proxy' = 'exact';
  ibo: IboCache | null = null;
  solvent: string | null = null;
  antiPairs = new Map<string, number[]>(); // "ANTI:k" -> [i, j] (atoms of the antibond)
  private basisCache: BasisCache | null = null;
  private orthCache: OrthCache | null = null;

  get level(): BasisLevel {
    return levelOf(this.method);
  }

  /** Single point at `mol`'s geometry, tracking every label asked for so far (live.Session.compute). */
  compute(mol: MolJSON, method: Method = 'GFN1-xTB', solvent: string | null = null): TBResult {
    solvent = solvent || null; // '' is gas phase (the UI sends null; the reference would treat '' as a new solvent)
    const numbers = mol.atoms.map((a) => zOf(a.el));
    const coords: Coords = mol.atoms.map((a) => [a.x, a.y, a.z]);
    const mult = Math.trunc(mol.mult ?? 1);
    const same =
      this.numbers !== null &&
      this.numbers.length === numbers.length &&
      this.numbers.every((z, i) => z === numbers[i]) &&
      this.charge === mol.charge &&
      this.mult === mult &&
      this.method === method;
    const jumped = !same || this.coords === null || maxAbsDiff(this.coords, coords) > RETRACK_ANGSTROM;
    if (same && this.result !== null && this.solvent === solvent && this.coords && sameCoords(this.coords, coords)) {
      return this.result; // nothing moved: keep the wavefunction, tracking and IBO caches
    }
    const r = singlepoint(mol, method, solvent);
    if (jumped) {
      this.tracked.clear();
    } else {
      this.retrack(r, coords, levelOf(method));
    }
    this.solvent = solvent;
    this.numbers = numbers;
    this.charge = mol.charge;
    this.mult = mult;
    this.method = method;
    this.coords = coords.map((p) => p.slice());
    this.result = r;
    return r;
  }

  /** S, S^(1/2), S^(-1/2) and the AO->atom map at `coords` (cached for the latest geometry). */
  private basisAt(coords: Coords, level: BasisLevel): BasisCache {
    const c = this.basisCache;
    const key = `${level}:${this.numbers!.join(',')}`;
    if (c && c.key === key && sameCoords(c.coords, coords)) return c;
    const S = overlap(this.numbers!, coords, level);
    const { sHalf, sMhalf, aoatom } = orthBasis(S, this.numbers!, level);
    this.basisCache = { coords: coords.map((p) => p.slice()), key, S, sHalf, sMhalf, aoatom };
    return this.basisCache;
  }

  private ibosAt(coords: Coords, r: TBResult, level: BasisLevel): IboCache {
    const { S } = this.basisAt(coords, level);
    const { C, q } = ibosOf(S, this.numbers!, level, occupiedBlock(r));
    this.ibo = { coords: coords.map((p) => p.slice()), result: r, C, q };
    return this.ibo;
  }

  /** Re-identify every tracked orbital at the new geometry by maximum overlap with its previous
   *  phase-aligned vector, and align the phase (live.Session._retrack). */
  private retrack(r: TBResult, newCoords: Coords, level: BasisLevel): void {
    const C = r.coefficients;
    const nao = C.n, nmo = C.m;
    let X: Mat | null = null;
    // Exact: <psi_old(R_old)|psi_new(R_new)> with the cross-geometry AO overlap. Falls back to the
    // normalised coefficient cosine if the integrals fail (IPEA1-xTB: no exported basis).
    try {
      X = crossOverlap(this.numbers!, this.coords!, newCoords, level);
      this.overlapKind = 'exact';
    } catch {
      X = null;
      this.overlapKind = 'proxy';
    }
    const exact = X !== null;
    // |old vector . new canonical orbitals| for every new MO
    const projMO = (c: Float64Array): Float64Array => {
      const out = new Float64Array(nmo);
      if (exact) {
        const v = vecMat(c, X!); // length nao (new)
        for (let j = 0; j < nmo; j++) {
          let s = 0;
          for (let i = 0; i < nao; i++) s += v[i] * C.a[i * nmo + j];
          out[j] = Math.abs(s);
        }
      } else {
        const nc = Math.sqrt(dot(c, c));
        const norms = new Float64Array(nmo);
        for (let i = 0; i < nao; i++) for (let j = 0; j < nmo; j++) norms[j] += C.a[i * nmo + j] ** 2;
        for (let j = 0; j < nmo; j++) {
          let s = 0;
          for (let i = 0; i < nao; i++) s += (c[i] / nc) * (C.a[i * nmo + j] / Math.sqrt(norms[j]));
          out[j] = Math.abs(s);
        }
      }
      return out;
    };
    // overlap of an old vector with one new AO-basis vector
    const ovWith = (old: Float64Array, c: Float64Array): number => (exact ? Math.abs(dot(old, matvec(X!, c))) : Math.abs(dot(old, c)));

    let Cibo: IboCache | null = null;
    for (const [key, t] of [...this.tracked.entries()]) {
      const up = key.toUpperCase();
      if (up.startsWith('ANTI:')) {
        // rebuild the antibonds of the same atom pair at the new geometry, keep the best match
        if (Cibo === null) Cibo = this.ibosAt(newCoords, r, level);
        const b = this.basisAt(newCoords, level);
        const pair = this.antiPairs.get(key)!;
        const cands = bondOrbitalsOf(this.numbers!, level, Cibo.C, Cibo.q, pair, b.sHalf, b.aoatom).filter((d) => d.xs !== null);
        if (!cands.length) {
          this.tracked.delete(key);
          continue;
        }
        const cs = cands.map((d) => matvec(b.sMhalf, d.xs!));
        const ov = cs.map((c) => ovWith(t.coeffs, c));
        const j = argmax(ov);
        const c = dot(t.coeffs, cs[j]) >= 0 ? cs[j] : cs[j].map((v) => -v);
        this.tracked.set(key, { label: t.label, index: cands[j].ibo, coeffs: Float64Array.from(c), overlap: ov[j] });
        continue;
      }
      if (up.startsWith('IBO')) {
        if (Cibo === null) Cibo = this.ibosAt(newCoords, r, level);
        const nocc = Cibo.C.m;
        const ov = new Float64Array(nocc);
        const v = exact ? vecMat(t.coeffs, X!) : t.coeffs;
        for (let j = 0; j < nocc; j++) {
          let s = 0;
          for (let i = 0; i < nao; i++) s += v[i] * Cibo.C.a[i * nocc + j];
          ov[j] = Math.abs(s);
        }
        const j = argmax(ov);
        let c = column(Cibo.C, j);
        if (dot(t.coeffs, c) < 0) c = c.map((x) => -x);
        this.tracked.set(key, { label: t.label, index: j, coeffs: c, overlap: ov[j] });
        continue;
      }
      const ov = projMO(t.coeffs);
      const j = argmax(ov);
      let c = column(C, j);
      if (dot(t.coeffs, c) < 0) c = c.map((x) => -x); // phase: same-geometry-ish sign test is fine for small steps
      this.tracked.set(key, { label: t.label, index: j, coeffs: c, overlap: ov[j] });
    }
  }

  /** Index and phase-aligned coefficients for a label, starting tracking if new (live.Session.resolve). */
  resolve(label: string): Tracked {
    const r = this.result;
    if (r === null) throw new Error('no calculation yet');
    const have = this.tracked.get(label);
    if (have) return have;
    const up = label.toUpperCase();
    if (up.startsWith('ANTI:')) {
      const k = labelInt(label);
      const d = this.bondEntry(k);
      const c = flipToLargestPositive(matvec(this.orth().sMhalf, d.xs!));
      this.antiPairs.set(label, d.atoms);
      const t: Tracked = { label, index: k, coeffs: c, overlap: 1.0 };
      this.tracked.set(label, t);
      return t;
    }
    if (up.startsWith('IBO')) {
      const k = labelInt(label);
      const ib = this.ibos();
      if (k < 0 || k >= ib.C.m) throw new Error(`IBO ${k} does not exist (${ib.C.m} localised orbitals)`);
      const t: Tracked = { label, index: k, coeffs: flipToLargestPositive(column(ib.C, k)), overlap: 1.0 };
      this.tracked.set(label, t);
      return t;
    }
    const idx = indexForLabel(r, label);
    if (idx < 0 || idx >= r.coefficients.m) throw new Error(`orbital ${label} (index ${idx}) is outside the ${r.coefficients.m} orbitals`);
    // deterministic initial phase: largest coefficient positive
    const t: Tracked = { label, index: idx, coeffs: flipToLargestPositive(column(r.coefficients, idx)), overlap: 1.0 };
    this.tracked.set(label, t);
    return t;
  }

  /** S^(1/2), S^(-1/2), AO->atom map and the orthogonal-basis Fock matrix (cached per geometry). */
  orth(): OrthCache {
    const c = this.orthCache;
    const r = this.result!;
    if (c && c.result === r && sameCoords(c.coords, this.coords!)) return c;
    const b = this.basisAt(this.coords!, this.level);
    this.orthCache = { ...b, F: fockOrth(b.sHalf, r.coefficients, r.orbitalEnergies), result: r };
    return this.orthCache;
  }

  /** IBOs for the current geometry (cached per geometry). */
  ibos(): IboCache {
    if (this.ibo && this.ibo.result === this.result && sameCoords(this.ibo.coords, this.coords!)) return this.ibo;
    return this.ibosAt(this.coords!, this.result!, this.level);
  }

  /** Bonding / antibonding / lone-pair orbitals on the selected atoms, labelled for the UI. */
  bondOrbitals(atoms: number[]): BondOrbitalRow[] {
    const ib = this.ibos(), o = this.orth();
    const sym = this.numbers!.map(symbolOf);
    const name = (d: BondOrbital) => d.atoms.map((a) => `${sym[a]}${a + 1}`).join('–');
    const greek = { sigma: 'σ', pi: 'π', n: 'n' } as const;
    const out: BondOrbitalRow[] = [];
    for (const d of bondOrbitalsOf(this.numbers!, this.level, ib.C, ib.q, atoms, o.sHalf, o.aoatom)) {
      const e = dot(d.x, matvec(o.F, d.x)) * HARTREE_TO_EV;
      out.push({ label: `IBO:${d.ibo}`, name: `${greek[d.kind]}(${name(d)})`, kind: d.kind, occupied: true, energy_ev: npRound(e, 3), pol: d.pol, atoms: d.atoms });
      if (d.xs !== null) {
        const es = dot(d.xs, matvec(o.F, d.xs)) * HARTREE_TO_EV;
        out.push({ label: `ANTI:${d.ibo}`, name: `${greek[d.kind]}*(${name(d)})`, kind: d.kind + '*', occupied: false, energy_ev: npRound(es, 3), pol: [...d.pol].reverse(), atoms: d.atoms });
      }
    }
    return out;
  }

  /** The two-centre decomposition of IBO k (for building its antibond). */
  private bondEntry(k: number): BondOrbital {
    const ib = this.ibos(), o = this.orth();
    if (k < 0 || k >= ib.q.n) throw new Error(`IBO ${k} does not exist (${ib.q.n} localised orbitals)`);
    const nat = ib.q.m;
    const qk = Array.from(ib.q.a.subarray(k * nat, (k + 1) * nat));
    const pair = argsortDesc(qk).slice(0, 2).sort((a, b) => a - b);
    for (const d of bondOrbitalsOf(this.numbers!, this.level, ib.C, ib.q, pair, o.sHalf, o.aoatom)) {
      if (d.ibo === k && d.xs !== null) return d;
    }
    throw new Error(`IBO ${k} is not a two-centre bond; it has no antibond`);
  }

  /** Orthogonal-basis vector of a tracked/bond orbital label (for couplings). */
  private orbitalVector(label: string): Float64Array {
    const t = this.resolve(label);
    return matvec(this.orth().sHalf, t.coeffs);
  }

  /** NBO-style E(2) proxy between two orbital labels on the current wavefunction. */
  donorAcceptor(donor: string, acceptor: string) {
    const o = this.orth();
    const d = e2(o.F, this.orbitalVector(donor), this.orbitalVector(acceptor));
    return {
      F_da_kcal: npRound(d.F_da * HARTREE_TO_KCAL, 2),
      E2_kcal: npRound(d.E2 * HARTREE_TO_KCAL, 2),
      e_donor_ev: npRound(d.e_donor * HARTREE_TO_EV, 3),
      e_acceptor_ev: npRound(d.e_acceptor * HARTREE_TO_EV, 3),
      method: `${this.result!.method}, NBO-style E(2) proxy (IBO bonds, two-hybrid antibonds)`,
    };
  }

  /** Energy (eV), occupation and display name for any label the UI can show. */
  orbitalInfo(label: string, t: Tracked) {
    const r = this.result!;
    const up = label.toUpperCase();
    if (up.startsWith('IBO') || up.startsWith('ANTI:')) {
      const o = this.orth();
      const x = matvec(o.sHalf, t.coeffs);
      const e = dot(x, matvec(o.F, x)) * HARTREE_TO_EV;
      return { energy_ev: npRound(e, 3), occupation: up.startsWith('IBO') ? 2.0 : 0.0, now_called: label };
    }
    return {
      energy_ev: npRound(r.orbitalEnergies[t.index] * HARTREE_TO_EV, 3),
      occupation: r.occupations[t.index],
      now_called: orbitalLabel(r, t.index),
    };
  }
}

/** int(label.split(":")[1]) */
function labelInt(label: string): number {
  const k = Number.parseInt(label.split(':')[1] ?? '', 10);
  if (Number.isNaN(k)) throw new Error(`invalid literal for int() in label ${JSON.stringify(label)}`);
  return k;
}

export function indexForLabel(r: TBResult, label: string): number {
  const l = label.trim().toUpperCase();
  const num = (s: string): number => {
    if (!/^[+-]?\d+$/.test(s.trim())) throw new Error(`unknown orbital label ${pyRepr(l)}`);
    return Number.parseInt(s, 10);
  };
  if (l.startsWith('#')) return num(l.slice(1));
  const h = homoOf(r);
  if (l === 'HOMO') return h;
  if (l === 'LUMO') return h + 1;
  if (l.startsWith('HOMO-')) return h - num(l.slice(5));
  if (l.startsWith('LUMO+')) return h + 1 + num(l.slice(5));
  throw new Error(`unknown orbital label ${pyRepr(l)}`);
}

const pyRepr = (s: string): string => `'${s}'`;

export function orbitalLabel(r: TBResult, idx: number): string {
  const h = homoOf(r);
  if (idx === h) return 'HOMO';
  if (idx === h + 1) return 'LUMO';
  if (idx < h) return `HOMO-${h - idx}`;
  return `LUMO+${idx - h - 1}`;
}

/** The orbital window around the HOMO the UI lists (live.orbital_table). */
export function orbitalTable(r: TBResult, window = 6) {
  const h = homoOf(r);
  const lo = Math.max(0, h - window + 1), hi = Math.min(r.orbitalEnergies.length, h + 1 + window);
  const rows: { index: number; label: string; energy_ev: number; occupation: number }[] = [];
  for (let k = lo; k < hi; k++) {
    rows.push({
      index: k,
      label: orbitalLabel(r, k),
      energy_ev: npRound(r.orbitalEnergies[k] * HARTREE_TO_EV, 3),
      occupation: npRound(r.occupations[k], 3),
    });
  }
  return rows;
}

/** Per-atom share of an MO, Lowdin-free proxy: sum of squared coefficients per atom.
 *
 *  PROXY: the real quantity needs the AO overlap (Mulliken/Lowdin; see ibo.lowdinShares). In the
 *  GFN minimal bases the squared-coefficient share is close for valence orbitals but not exact. */
export function atomContributions(r: TBResult, numbers: ArrayLike<number>, idx: number, level: BasisLevel): number[] {
  const C = r.coefficients;
  const out: number[] = [];
  let pos = 0;
  for (let a = 0; a < numbers.length; a++) {
    let k = 0;
    for (const sh of shellsFor(numbers[a], level)) k += 2 * sh.l + 1;
    let s = 0;
    for (let i = pos; i < pos + k; i++) s += C.a[i * C.m + idx] ** 2;
    out.push(s);
    pos += k;
  }
  const tot = out.reduce((p, v) => p + v, 0) || 1.0;
  return out.map((v) => npRound(v / tot, 4));
}
