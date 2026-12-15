// GFN1/GFN2 contracted shells per element, from the static basis JSON (app/src/data/
// gfn{1,2}-basis.json, written by tools/goldens/basis_json.py from xtb's Molden [GTO] blocks).
// Port of the normalisation in basis.shells_for / _prim_norm / _primitive_overlap (desktop).
//
// AO order follows tblite: per shell, s; p as (y, z, x) (real spherical m = -1, 0, +1); d as
// m = -2..2, i.e. (xy, yz, z2, xz, x2-y2). IPEA1-xTB has a larger basis that xtb does not export,
// so level 0 raises, exactly as the reference does.

import type { BasisLevel, Shell } from './types';
import gfn1 from '../data/gfn1-basis.json';
import gfn2 from '../data/gfn2-basis.json';

export interface BasisJSON {
  level: number;
  shells: Record<string, [number, number[], number[]][]>;
}

const tables = new Map<number, BasisJSON>();
const cache = new Map<string, Shell[]>();
registerBasis(gfn1 as unknown as BasisJSON);
registerBasis(gfn2 as unknown as BasisJSON);

/** Register a parsed gfn<level>-basis.json. Both shipped tables are registered at import (they
 *  are bundled into the worker, ~90 kB); this is for tests or an alternative table. */
export function registerBasis(doc: BasisJSON): void {
  tables.set(doc.level, doc);
  for (const k of [...cache.keys()]) if (k.startsWith(`${doc.level}:`)) cache.delete(k);
}

export function hasBasis(level: number): boolean {
  return tables.has(level);
}

export function levelOf(method: string | null | undefined): BasisLevel {
  const m = (method ?? '').toUpperCase();
  if (m.startsWith('IPEA')) return 0;
  return m.startsWith('GFN1') ? 1 : 2;
}

function noIpea(): Error {
  return new Error("orbitals can't be drawn for IPEA1-xTB: its basis isn't exported by xtb; use GFN1-xTB or GFN2-xTB for orbitals");
}

function doubleFact(n: number): number {
  return n <= 0 ? 1 : n * doubleFact(n - 2);
}

/** Normalisation of a Cartesian x^l-type Gaussian primitive (basis._prim_norm). */
export function primNorm(a: number, l: number): number {
  return (2 * a / Math.PI) ** 0.75 * (4 * a) ** (l / 2) / Math.sqrt(doubleFact(2 * l - 1));
}

/** Contracted shells of element z in basis `level` (basis.shells_for). */
export function shellsFor(z: number, level: BasisLevel): Shell[] {
  if (level === 0) throw noIpea();
  const key = `${level}:${z}`;
  const hit = cache.get(key);
  if (hit) return hit;
  const doc = tables.get(level);
  if (!doc) throw new Error(`GFN${level} basis not loaded (registerBasis)`);
  const raw = doc.shells[String(z)];
  if (!raw) throw new Error(`no GFN${level} basis for element Z = ${z}`);
  const out: Shell[] = raw.map(([l, exps, cs]) => {
    const e = Float64Array.from(exps);
    // xtb's Molden coefficients multiply UNnormalised primitives; convert to coefficients of
    // normalised primitives, then normalise the contraction: c^T S_prim c = 1.
    const c = Float64Array.from(cs, (v, k) => v / primNorm(e[k], l));
    let norm = 0;
    for (let i = 0; i < e.length; i++) {
      for (let j = 0; j < e.length; j++) {
        const s = Math.sqrt(e[i] * e[j]);
        norm += c[i] * c[j] * (2 * s / (e[i] + e[j])) ** (l + 1.5);
      }
    }
    const f = 1 / Math.sqrt(norm);
    for (let k = 0; k < c.length; k++) c[k] *= f;
    return { l, exps: e, coefs: c };
  });
  cache.set(key, out);
  return out;
}

/** Number of AOs for a composition. */
export function nao(numbers: ArrayLike<number>, level: BasisLevel): number {
  let n = 0;
  for (let k = 0; k < numbers.length; k++) for (const sh of shellsFor(numbers[k], level)) n += 2 * sh.l + 1;
  return n;
}

/** Atom index of each AO, tblite order (integrals.ao_atom). */
export function aoAtom(numbers: ArrayLike<number>, level: BasisLevel): Int32Array {
  const out: number[] = [];
  for (let k = 0; k < numbers.length; k++) for (const sh of shellsFor(numbers[k], level)) for (let f = 0; f < 2 * sh.l + 1; f++) out.push(k);
  return Int32Array.from(out);
}

/** Angular momentum of each AO, tblite order (integrals.ao_l). */
export function aoL(numbers: ArrayLike<number>, level: BasisLevel): Int32Array {
  const out: number[] = [];
  for (let k = 0; k < numbers.length; k++) for (const sh of shellsFor(numbers[k], level)) for (let f = 0; f < 2 * sh.l + 1; f++) out.push(sh.l);
  return Int32Array.from(out);
}
