// Exact AO overlap integrals over the GFN1/GFN2 contracted Gaussian basis, in tblite AO order.
// Replaces integrals.overlap / integrals.cross_overlap (PySCF int1e_ovlp / intor_cross) with an
// Obara-Saika implementation for s, p, d (l <= 2).
//
// Conventions reproduced from the reference:
//  * Units. PySCF (unit="Angstrom") converts with BOHR = 0.52917721092 (pyscf.data.nist.BOHR,
//    the CODATA-2010 value) by DIVIDING the Angstrom coordinates: x_bohr = x_ang / BOHR. That is
//    what BOHR_PER_ANG below does (not a multiplication by a rounded reciprocal).
//  * Normalisation. shells.ts coefficients multiply NORMALISED x^l primitives with a unit-norm
//    contraction. PySCF re-normalises each contracted function itself (spherical, unit norm), so
//    the reference diagonal is 1 to ~1e-15 (observed range 0.9999999999999997 .. 1.0000000000000004,
//    d shells included). Here every contracted spherical AO is normalised analytically to exactly
//    unit self-overlap, which is the same function PySCF ends with.
//  * Real spherical order. p: tblite (y, z, x); d: m = -2..2 = (xy, yz, 3z2-r2, xz, x2-y2), all with
//    positive sign (PySCF cart2sph), s trivial.
//
// Screening: a shell pair is skipped when exp(-mu_min R^2) < 1e-18, with mu_min the smallest
// primitive reduced exponent of the pair, so every primitive prefactor exp(-mu R^2) is < 1e-18
// (relative to the unit-norm AOs; polynomial factors are O(R^2) at most). This leaves the 1e-10
// match untouched; it matters only for distant atoms in big molecules.
//
// The overlap is the exact AO overlap, not a proxy. (The Python code uses it for tracking between
// geometries and for Lowdin/IBO; the identity-metric proxy in orbitals.overlap_matrix is the
// approximation.)

import type { BasisLevel, Mat } from './types';
import { mat } from './types';
import { primNorm, shellsFor } from './shells';

/** PySCF: coordinates in bohr = angstrom / BOHR, BOHR = 0.52917721092. */
const PYSCF_BOHR = 0.52917721092;
const SCREEN = 41.4465316739; // -ln(1e-18)

// Cartesian monomial exponents per l (x^a y^b z^c), in the order used by the transforms.
const CART: number[][][] = [
  [[0, 0, 0]],
  [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
  [[2, 0, 0], [1, 1, 0], [1, 0, 1], [0, 2, 0], [0, 1, 1], [0, 0, 2]],
];
const S3 = 1 / (2 * Math.sqrt(3));
// real spherical rows over the Cartesian monomials, tblite AO order, equal-norm scaling (a
// further per-shell scalar makes them exactly unit-norm)
const SPH: number[][][] = [
  [[1]],
  [[0, 1, 0], [0, 0, 1], [1, 0, 0]], // y, z, x
  [
    [0, 1, 0, 0, 0, 0], // xy
    [0, 0, 0, 0, 1, 0], // yz
    [-S3, 0, 0, -S3, 0, 2 * S3], // (2z2 - x2 - y2) / (2 sqrt 3)
    [0, 0, 1, 0, 0, 0], // xz
    [0.5, 0, 0, -0.5, 0, 0], // (x2 - y2) / 2
  ],
];
const NCART = [1, 3, 6];
const NSPH = [1, 3, 5];

interface PShell {
  l: number;
  nprim: number;
  exps: Float64Array;
  w: Float64Array; // coef * primitive norm * spherical-normalisation scalar
  emin: number;
}

const shellCache = new Map<string, PShell[]>();

/** Per-element shells prepared for integration (weights include the unit-norm scalar). */
function pshells(z: number, level: BasisLevel): PShell[] {
  const key = `${level}:${z}`;
  const hit = shellCache.get(key);
  if (hit) return hit;
  const out = shellsFor(z, level).map((sh): PShell => {
    if (sh.l > 2) throw new Error(`overlap: shells with l = ${sh.l} are not supported (l <= 2 only)`);
    const n = sh.exps.length;
    const w = new Float64Array(n);
    for (let k = 0; k < n; k++) w[k] = sh.coefs[k] * primNorm(sh.exps[k], sh.l);
    // self-overlap of the representative function (x, xy for l=1,2): sum w_i w_j (pi/g)^1.5 / (2g)^l'
    // with l' = l for l <= 1 and 2 for xy (<x2y2> = (1/2g)^2): one factor 1/(2g) per Cartesian power pair
    const per = sh.l === 0 ? 0 : sh.l === 1 ? 1 : 2;
    let nn = 0;
    for (let i = 0; i < n; i++) {
      for (let j = 0; j < n; j++) {
        const g = sh.exps[i] + sh.exps[j];
        nn += w[i] * w[j] * (Math.PI / g) ** 1.5 / (2 * g) ** per;
      }
    }
    const f = 1 / Math.sqrt(nn);
    for (let k = 0; k < n; k++) w[k] *= f;
    let emin = Infinity;
    for (let k = 0; k < n; k++) emin = Math.min(emin, sh.exps[k]);
    return { l: sh.l, nprim: n, exps: sh.exps, w, emin };
  });
  shellCache.set(key, out);
  return out;
}

interface Layout {
  nao: number;
  shells: { sh: PShell; atom: number; ao: number }[];
  coords: Float64Array; // bohr, 3 per atom
}

function layout(numbers: ArrayLike<number>, coordsAng: ArrayLike<ArrayLike<number>>, level: BasisLevel): Layout {
  const nat = numbers.length;
  if (coordsAng.length !== nat) throw new Error('overlap: numbers and coordinates differ in length');
  const coords = new Float64Array(3 * nat);
  for (let a = 0; a < nat; a++) for (let d = 0; d < 3; d++) coords[3 * a + d] = coordsAng[a][d] / PYSCF_BOHR;
  const shells: Layout['shells'] = [];
  let ao = 0;
  for (let a = 0; a < nat; a++) {
    for (const sh of pshells(numbers[a], level)) {
      shells.push({ sh, atom: a, ao });
      ao += NSPH[sh.l];
    }
  }
  return { nao: ao, shells, coords };
}

// scratch
const Sx = new Float64Array(9), Sy = new Float64Array(9), Sz = new Float64Array(9);
const cart = new Float64Array(36);

/** 1D overlap table S[i*3+j] for i <= la, j <= lb (Obara-Saika), without the Gaussian prefactor. */
function os1d(S: Float64Array, la: number, lb: number, xpa: number, xpb: number, inv2p: number): void {
  S[0] = 1;
  for (let j = 0; j < lb; j++) {
    S[j + 1] = xpb * S[j] + (j > 0 ? j * S[j - 1] * inv2p : 0);
  }
  for (let i = 0; i < la; i++) {
    for (let j = 0; j <= lb; j++) {
      let v = xpa * S[i * 3 + j];
      if (i > 0) v += i * S[(i - 1) * 3 + j] * inv2p;
      if (j > 0) v += j * S[i * 3 + j - 1] * inv2p;
      S[(i + 1) * 3 + j] = v;
    }
  }
}

/** Contracted spherical block of shells a (centre A) and b (centre B), added into out[ia.., ib..]. */
function block(
  A: PShell, ax: number, ay: number, az: number,
  B: PShell, bx: number, by: number, bz: number,
  out: Float64Array, ld: number, io: number, jo: number,
): boolean {
  const dx = ax - bx, dy = ay - by, dz = az - bz;
  const r2 = dx * dx + dy * dy + dz * dz;
  const la = A.l, lb = B.l;
  if (A.emin * B.emin / (A.emin + B.emin) * r2 > SCREEN) return false;
  const na = NCART[la], nb = NCART[lb];
  cart.fill(0, 0, na * nb);
  const ca = CART[la], cb = CART[lb];
  for (let i = 0; i < A.nprim; i++) {
    const al = A.exps[i];
    for (let j = 0; j < B.nprim; j++) {
      const be = B.exps[j];
      const p = al + be;
      const mu = al * be / p;
      const arg = mu * r2;
      if (arg > SCREEN) continue;
      const wt = A.w[i] * B.w[j] * (Math.PI / p) ** 1.5 * Math.exp(-arg);
      const inv2p = 0.5 / p;
      const px = (al * ax + be * bx) / p, py = (al * ay + be * by) / p, pz = (al * az + be * bz) / p;
      os1d(Sx, la, lb, px - ax, px - bx, inv2p);
      os1d(Sy, la, lb, py - ay, py - by, inv2p);
      os1d(Sz, la, lb, pz - az, pz - bz, inv2p);
      for (let u = 0; u < na; u++) {
        const [i1, i2, i3] = ca[u];
        for (let v = 0; v < nb; v++) {
          const [j1, j2, j3] = cb[v];
          cart[u * nb + v] += wt * Sx[i1 * 3 + j1] * Sy[i2 * 3 + j2] * Sz[i3 * 3 + j3];
        }
      }
    }
  }
  const Ta = SPH[la], Tb = SPH[lb];
  for (let u = 0; u < NSPH[la]; u++) {
    for (let v = 0; v < NSPH[lb]; v++) {
      let s = 0;
      for (let p = 0; p < na; p++) {
        const tp = Ta[u][p];
        if (tp === 0) continue;
        for (let q = 0; q < nb; q++) {
          const tq = Tb[v][q];
          if (tq !== 0) s += tp * tq * cart[p * nb + q];
        }
      }
      out[(io + u) * ld + jo + v] = s;
    }
  }
  return true;
}

/** <AO_A|AO_B> in tblite AO order (rows A, columns B) for two geometries/compositions (Angstrom). */
export function overlapBetween(
  numbersA: ArrayLike<number>, coordsAngA: ArrayLike<ArrayLike<number>>,
  numbersB: ArrayLike<number>, coordsAngB: ArrayLike<ArrayLike<number>>,
  level: BasisLevel,
): Mat {
  const LA = layout(numbersA, coordsAngA, level), LB = layout(numbersB, coordsAngB, level);
  const S = mat(LA.nao, LB.nao);
  for (const a of LA.shells) {
    const ax = LA.coords[3 * a.atom], ay = LA.coords[3 * a.atom + 1], az = LA.coords[3 * a.atom + 2];
    for (const b of LB.shells) {
      block(a.sh, ax, ay, az, b.sh, LB.coords[3 * b.atom], LB.coords[3 * b.atom + 1], LB.coords[3 * b.atom + 2], S.a, LB.nao, a.ao, b.ao);
    }
  }
  return S;
}

/** AO overlap S in tblite order (integrals.overlap). Symmetric; each shell pair computed once. */
export function overlap(numbers: ArrayLike<number>, coordsAng: ArrayLike<ArrayLike<number>>, level: BasisLevel): Mat {
  const L = layout(numbers, coordsAng, level);
  const n = L.nao;
  const S = mat(n, n);
  const tmp = new Float64Array(25);
  const sh = L.shells;
  for (let ia = 0; ia < sh.length; ia++) {
    const a = sh[ia];
    const ax = L.coords[3 * a.atom], ay = L.coords[3 * a.atom + 1], az = L.coords[3 * a.atom + 2];
    for (let ib = ia; ib < sh.length; ib++) {
      const b = sh[ib];
      if (!block(a.sh, ax, ay, az, b.sh, L.coords[3 * b.atom], L.coords[3 * b.atom + 1], L.coords[3 * b.atom + 2], tmp, 5, 0, 0)) continue;
      const na = NSPH[a.sh.l], nb = NSPH[b.sh.l];
      for (let u = 0; u < na; u++) {
        for (let v = 0; v < nb; v++) {
          const x = tmp[u * 5 + v];
          S.a[(a.ao + u) * n + b.ao + v] = x;
          S.a[(b.ao + v) * n + a.ao + u] = x;
        }
      }
    }
  }
  return S;
}

/** <AO(R_a)|AO(R_b)> in tblite order, same composition (integrals.cross_overlap). */
export function crossOverlap(
  numbers: ArrayLike<number>, coordsA: ArrayLike<ArrayLike<number>>, coordsB: ArrayLike<ArrayLike<number>>, level: BasisLevel,
): Mat {
  return overlapBetween(numbers, coordsA, numbers, coordsB, level);
}
