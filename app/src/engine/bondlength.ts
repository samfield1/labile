// The one bond order <-> length relation. The editor (drawing, snapping, reading an order off a
// length), Minimize and GFN TS all call this; nothing else may compute a bond length from an order.
//
// It is UFF's own rest length (Rappe et al. JACS 1992; parameters from RDKit, data/uff.json), which
// already contains a Pauling term, with that term re-scaled below order 1 for half bonds:
//
//   r(n) = R (1 - lam ln n) - rEN,   R = r1_i + r1_j (UFF valence radii of the two atom types)
//   rEN  = r1_i r1_j (sqrt Xi - sqrt Xj)^2 / (Xi r1_i + Xj r1_j)   (O'Keefe-Breese)
//   lam  = 0.1332 for n >= 1                       (UFF)
//   lam  = lambda_pair[A-B] for n < 1 if the pair was in the ts20 calibration, else lambda_ts
//
// lambda_pair and lambda_ts are fitted by tools/bondlength/fit.py on the median DFT half-bond
// lengths of the ts20 training papers (82 bonds: C-C, C-N, N-N, H-N, C-Br, C-I, C-H, B-H). Every
// other pair (C-O, O-H, all metals) uses lambda_ts: an extrapolation, flagged by hasTsData.
// Both branches meet at n = 1, so the curve is continuous and monotonic and the inverse is exact.
//
// Atom types follow UFF names: element plus hybridisation (_1, _2, _R, _3) read off the atom's
// drawn non-partial bonds. This is a convention, not a measurement; see docs/TS-REPLACE.md.
//
// History: until 2026-12-15 the editor used Pauling (c = 0.5) on Pyykko radii for partial bonds
// (C-C 0.5 -> 1.85 A) while Minimize and GFN TS held every partial bond at a per-pair ratio x
// radii sum regardless of order (C-C -> 2.22 A).
import uff from '../data/uff.json';

export const PARTIAL_HI = 0.85;
const TYPES = uff.types as unknown as Record<string, [number, number]>;
const LAMBDA: number = uff.lambda;
const LAMBDA_TS: number = uff.lambda_ts;
const LAMBDA_PAIR = uff.lambda_pair as Record<string, number>;
/** Smallest order the formula accepts; lower orders are clamped to this. */
export const MIN_ORDER = 1e-3;

function norm(el: string): string {
  const s = el.trim();
  return s.charAt(0).toUpperCase() + s.slice(1).toLowerCase();
}
const pairKey = (a: string, b: string): string => [norm(a), norm(b)].sort().join('-');

/** An atom as the formula sees it: element plus the orders of its other drawn bonds. */
export interface AtomEnd { el: string; orders?: readonly number[] }

/** UFF hybridisation suffix from the atom's non-partial bond orders. */
function hybrid(orders: readonly number[]): '1' | '2' | 'R' | '3' {
  const full = orders.filter((n) => n >= PARTIAL_HI);
  if (full.some((n) => n >= 2.5) || full.filter((n) => n >= 1.75).length >= 2) return '1';
  if (full.some((n) => n >= 1.25 && n < 1.75)) return 'R';
  if (full.some((n) => n >= 1.75)) return '2';
  return '3';
}

/** UFF atom type name for an element with the given bond orders, or null if UFF has none. */
export function uffType(el: string, orders: readonly number[] = []): string | null {
  const e = norm(el);
  if (e === 'H') return 'H_';
  const h = hybrid(orders);
  const tries = [`${e}_${h}`, h === 'R' ? `${e}_2` : '', `${e}_3`, `${e}_2`, `${e}_1`, e, `${e}_`];
  for (const t of tries) if (t && TYPES[t]) return t;
  // metals and others: first type whose name is this element followed by a non-letter (Pd4+2, S_3+2)
  for (const t of Object.keys(TYPES)) if (t.startsWith(e) && !/[a-z]/.test(t.charAt(e.length))) return t;
  return null;
}

function params(end: AtomEnd): [number, number] {
  const t = uffType(end.el, end.orders ?? []);
  return t ? TYPES[t] : [0.7, 5.0]; // unknown symbol (dummy atom): carbon-like, no EN correction
}

function terms(a: AtomEnd, b: AtomEnd): { R: number; rEN: number } {
  const [ri, xi] = params(a), [rj, xj] = params(b);
  const s = Math.sqrt(xi) - Math.sqrt(xj);
  return { R: ri + rj, rEN: (ri * rj * s * s) / (xi * ri + xj * rj) };
}

/** lam used below order 1 for this pair. */
export function lambdaTs(elA: string, elB: string): number {
  return LAMBDA_PAIR[pairKey(elA, elB)] ?? LAMBDA_TS;
}

/** True when the pair was in the ts20 calibration; false means its half-bond length is extrapolated. */
export function hasTsData(elA: string, elB: string): boolean {
  return pairKey(elA, elB) in LAMBDA_PAIR;
}

const end = (x: string | AtomEnd): AtomEnd => (typeof x === 'string' ? { el: x } : x);

/** Bond length (A) of a bond of `order` between two atoms. Pass AtomEnd to type the atoms by their
 *  other bonds; a bare element symbol types it as sp3 (or H_). */
export function bondLength(a: string | AtomEnd, b: string | AtomEnd, order: number): number {
  const A = end(a), B = end(b);
  const { R, rEN } = terms(A, B);
  const n = Math.max(order, MIN_ORDER);
  const lam = n >= 1 ? LAMBDA : lambdaTs(A.el, B.el);
  return R * (1 - lam * Math.log(n)) - rEN;
}

/** Exact inverse of bondLength for the same two atoms. */
export function orderOfLength(a: string | AtomEnd, b: string | AtomEnd, d: number): number {
  const A = end(a), B = end(b);
  const { R, rEN } = terms(A, B);
  const lam = d <= R - rEN ? LAMBDA : lambdaTs(A.el, B.el);
  return Math.exp((R - rEN - d) / (lam * R));
}

/** Length of a drawn half bond (order 0.5). */
export function tsLength(a: string | AtomEnd, b: string | AtomEnd): number {
  return bondLength(a, b, 0.5);
}

/** Orders of atom `idx`'s bonds, excluding the bond to `other`. Works for both bond shapes used in
 *  the app ({i, j, order} objects and [i, j, order] tuples). */
export function ordersAt(
  bonds: ReadonlyArray<{ i: number; j: number; order: number } | readonly [number, number, number]>,
  idx: number, other: number,
): number[] {
  const out: number[] = [];
  for (const b of bonds) {
    const [i, j, n] = Array.isArray(b) ? b : [(b as any).i, (b as any).j, (b as any).order];
    if ((i === idx && j !== other) || (j === idx && i !== other)) out.push(n);
  }
  return out;
}

/** Both ends of bond i-j typed for the given order: each atom's other bonds plus this one. */
export function bondEnds(
  el: (k: number) => string,
  bonds: ReadonlyArray<{ i: number; j: number; order: number } | readonly [number, number, number]>,
  i: number, j: number, order: number,
): [AtomEnd, AtomEnd] {
  return [
    { el: el(i), orders: [...ordersAt(bonds, i, j), order] },
    { el: el(j), orders: [...ordersAt(bonds, j, i), order] },
  ];
}
