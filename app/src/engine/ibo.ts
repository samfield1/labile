// Intrinsic bond orbitals, IBO labels, bond/antibond orbitals, the orthogonal-basis Fock matrix,
// NBO-style E(2) and Lowdin shares. Port of the non-PySCF parts of integrals.py (desktop).
// The AO overlap S is an INPUT everywhere (overlap.ts computes it); nothing here builds it.
//
// Orbitals are never indexed by number across geometries (commitment 2): these functions take
// the occupied coefficient block of ONE wavefunction. Tracking lives elsewhere (orbitals follow).
//
// PROXY caveats carried over from the reference:
//  * GFN's basis is already a minimal valence basis, so the IAOs are the Lowdin-orthogonalised
//    AOs themselves; IBOs maximise sum_A sum_i (q_i^A)^4 on those charges (Knizia, JCTC 2013).
//  * The antibond sigma* = b h_A - a h_B is the orthogonal combination of the same two hybrids; it
//    has no delocalisation tails. E(2) = 2 F_da^2 / (F_aa - F_dd) is an NBO-STYLE proxy on a
//    minimal-basis xTB wavefunction (real NBO uses NAOs from a full-basis SCF), energies are Fock
//    diagonals in the orthogonal basis. Use the trends, not the absolute kcal/mol.
//  * Open shells: tblite returns ONE set of spatial orbitals with spin-summed occupations, so a
//    caller selecting occupation > 0.5 (as live.py does) includes the SOMO as a doubly occupied
//    orbital. This module does not choose occupied orbitals; it localises what it is given.

import type { BasisLevel, Mat } from './types';
import { mat } from './types';
import { sqrtAndInvSqrt, matmul } from './linalg';
import { aoAtom, aoL } from './shells';

export interface BondOrbital {
  kind: 'sigma' | 'pi' | 'n';
  ibo: number;
  atoms: number[];
  /** polarisation (a^2, b^2), rounded to 3 dp; [1] for a lone pair */
  pol: number[];
  /** orthogonal-basis vector of the bond / lone pair, length nao */
  x: Float64Array;
  /** orthogonal-basis vector of the antibond (null for lone pairs) */
  xs: Float64Array | null;
}

/** S^(1/2), S^(-1/2) and the AO->atom map (integrals.orth_basis), from a given S. */
export function orthBasis(S: Mat, numbers: ArrayLike<number>, level: BasisLevel): { sHalf: Mat; sMhalf: Mat; aoatom: Int32Array } {
  const { half, mhalf } = sqrtAndInvSqrt(S);
  return { sHalf: half, sMhalf: mhalf, aoatom: aoAtom(numbers, level) };
}

/** Fock matrix in the Lowdin-orthogonalised AO basis from canonical MOs (C^T S C = 1):
 *  U diag(eps) U^T with U = S^(1/2) C. C is nao x nmo. */
export function fockOrth(sHalf: Mat, C: Mat, eps: Float64Array): Mat {
  const U = matmul(sHalf, C);
  const n = U.n, m = U.m;
  const Us = mat(n, m);
  for (let i = 0; i < n; i++) for (let k = 0; k < m; k++) Us.a[i * m + k] = U.a[i * m + k] * eps[k];
  const F = mat(n, n);
  for (let i = 0; i < n; i++) {
    for (let j = 0; j < n; j++) {
      let s = 0;
      for (let k = 0; k < m; k++) s += Us.a[i * m + k] * U.a[j * m + k];
      F.a[i * n + j] = s;
    }
  }
  return F;
}

function atomStarts(aoatom: Int32Array, nat: number): Int32Array {
  // AOs are contiguous per atom (searchsorted of arange(nat) in the reference)
  const starts = new Int32Array(nat + 1);
  let p = 0;
  for (let a = 0; a < nat; a++) {
    starts[a] = p;
    while (p < aoatom.length && aoatom[p] === a) p++;
  }
  starts[nat] = aoatom.length;
  return starts;
}

/** Intrinsic bond orbitals (integrals.ibos): Jacobi sweeps with Knizia's closed-form p = 4
 *  rotation, i < j order, same thresholds and convergence as the reference. Returns the IBOs in
 *  the tblite AO basis (nao x nocc, S^(-1/2) X) and the per-atom IAO charges (nocc x natom).
 *  `exponent` is accepted for signature parity; the closed form is p = 4 only, as the reference. */
export function ibos(S: Mat, numbers: ArrayLike<number>, level: BasisLevel, cOcc: Mat, exponent = 4, maxIter = 300): { C: Mat; q: Mat } {
  if (exponent !== 4) throw new Error('ibos: only the p = 4 closed-form rotation is implemented (as the reference)');
  const nao = cOcc.n, n = cOcc.m, nat = numbers.length;
  const { sHalf, sMhalf, aoatom } = orthBasis(S, numbers, level);
  const starts = atomStarts(aoatom, nat);
  // X = S^(1/2) cOcc stored as columns (contiguous per orbital)
  const X: Float64Array[] = [];
  for (let k = 0; k < n; k++) {
    const col = new Float64Array(nao);
    for (let i = 0; i < nao; i++) {
      let s = 0;
      for (let t = 0; t < nao; t++) s += sHalf.a[i * nao + t] * cOcc.a[t * n + k];
      col[i] = s;
    }
    X.push(col);
  }
  const Qii = new Float64Array(nat), Qjj = new Float64Array(nat), Qij = new Float64Array(nat);
  for (let it = 0; it < maxIter; it++) {
    let changed = 0;
    for (let i = 0; i < n; i++) {
      for (let j = i + 1; j < n; j++) {
        const xi = X[i], xj = X[j];
        for (let a = 0; a < nat; a++) {
          let si = 0, sj = 0, sx = 0;
          for (let p = starts[a]; p < starts[a + 1]; p++) {
            si += xi[p] * xi[p]; sj += xj[p] * xj[p]; sx += xi[p] * xj[p];
          }
          Qii[a] = si; Qjj[a] = sj; Qij[a] = sx;
        }
        let A = 0, B = 0;
        for (let a = 0; a < nat; a++) {
          const qi = Qii[a], qj = Qjj[a], qx = Qij[a];
          A += -(qi ** 4) - qj ** 4 + 6 * (qi ** 2 + qj ** 2) * qx ** 2 + qi ** 3 * qj + qi * qj ** 3;
          B += 4 * qx * (qi ** 3 - qj ** 3);
        }
        if (A * A + B * B < 1e-20) continue;
        const phi = 0.25 * Math.atan2(B, -A);
        if (Math.abs(phi) < 1e-10) continue;
        const cs = Math.cos(phi), sn = Math.sin(phi);
        for (let p = 0; p < nao; p++) {
          const a = xi[p], b = xj[p];
          xi[p] = cs * a + sn * b;
          xj[p] = -sn * a + cs * b;
        }
        changed = Math.max(changed, Math.abs(phi));
      }
    }
    if (changed < 1e-8) break;
  }
  const C = mat(nao, n), q = mat(n, nat);
  for (let k = 0; k < n; k++) {
    const x = X[k];
    for (let i = 0; i < nao; i++) {
      let s = 0;
      for (let t = 0; t < nao; t++) s += sMhalf.a[i * nao + t] * x[t];
      C.a[i * n + k] = s;
    }
    for (let a = 0; a < nat; a++) {
      let s = 0;
      for (let p = starts[a]; p < starts[a + 1]; p++) s += x[p] * x[p];
      q.a[k * nat + a] = s;
    }
  }
  return { C, q };
}

/** Indices of the largest entries first. Stable on ties (numpy's default argsort of -q is
 *  quicksort, which is not guaranteed stable above 16 elements; for fewer it is insertion sort,
 *  hence stable, so small molecules match exactly). */
function argsortDesc(q: ArrayLike<number>): number[] {
  return Array.from({ length: q.length }, (_, i) => i).sort((a, b) => q[b] - q[a] || a - b);
}

/** 'N3 lone pair', 'C1–N8 bond' (en dash), or a 3-centre label, from the IAO charges of one IBO. */
export function iboLabel(q: ArrayLike<number>, symbols: string[], cutoff = 0.15): string {
  const idx = argsortDesc(q).filter((a) => q[a] > cutoff).slice(0, 3);
  const names = idx.map((a) => `${symbols[a]}${a + 1}`);
  if (idx.length === 1) return q[idx[0]] > 0.8 ? `${names[0]} lone pair` : `${names[0]} (diffuse)`;
  if (idx.length === 2) return `${names[0]}–${names[1]} bond`;
  return names.join('–') + ' 3c';
}

/** Bonds (sigma/pi) and their antibonds on a selected pair, or lone pairs and bonds of one atom
 *  (integrals.bond_orbitals). cIbo is nao x nocc, q is nocc x natom. */
export function bondOrbitals(
  numbers: ArrayLike<number>, level: BasisLevel, cIbo: Mat, q: Mat, atoms: number[], sHalf: Mat, aoatom: Int32Array,
): BondOrbital[] {
  const lmask = aoL(numbers, level);
  const nao = cIbo.n, nocc = q.n, nat = q.m;
  const out: BondOrbital[] = [];
  for (let k = 0; k < nocc; k++) {
    const qk = Array.from(q.a.subarray(k * nat, (k + 1) * nat));
    const top = argsortDesc(qk).slice(0, 2);
    const x = new Float64Array(nao);
    for (let i = 0; i < nao; i++) {
      let s = 0;
      for (let t = 0; t < nao; t++) s += sHalf.a[i * nao + t] * cIbo.a[t * nocc + k];
      x[i] = s;
    }
    if (qk[top[0]] > 0.8) { // one-centre: lone pair
      if (atoms.includes(top[0]) && atoms.length === 1) out.push({ kind: 'n', ibo: k, atoms: [top[0]], pol: [1.0], x, xs: null });
      continue;
    }
    if (top.length < 2 || qk[top[0]] + qk[top[1]] < 0.8 || qk[top[1]] < 0.1) continue; // 3-centre or diffuse
    const pair = [...top].sort((a, b) => a - b);
    if (atoms.length === 2 && !(pair[0] === Math.min(atoms[0], atoms[1]) && pair[1] === Math.max(atoms[0], atoms[1]))) continue;
    if (atoms.length === 1 && !pair.includes(atoms[0])) continue;
    const [i, j] = pair;
    const xa = new Float64Array(nao), xb = new Float64Array(nao);
    let na = 0, nb = 0;
    for (let p = 0; p < nao; p++) {
      if (aoatom[p] === i) { xa[p] = x[p]; na += x[p] * x[p]; }
      if (aoatom[p] === j) { xb[p] = x[p]; nb += x[p] * x[p]; }
    }
    let a = Math.sqrt(na), b = Math.sqrt(nb);
    const ha = xa.map((v) => v / a), hb = xb.map((v) => v / b);
    const n = Math.hypot(a, b);
    a /= n; b /= n;
    let sa = 0, sb = 0;
    for (let p = 0; p < nao; p++) if (lmask[p] === 0) { sa += ha[p] * ha[p]; sb += hb[p] * hb[p]; }
    const xs = new Float64Array(nao);
    for (let p = 0; p < nao; p++) xs[p] = b * ha[p] - a * hb[p];
    out.push({
      kind: Math.max(sa, sb) > 0.05 ? 'sigma' : 'pi', ibo: k, atoms: [i, j],
      pol: [roundHalfEven(a * a, 3), roundHalfEven(b * b, 3)], x, xs,
    });
  }
  const order = { sigma: 0, pi: 1, n: 2 };
  out.sort((p, r) => order[p.kind] - order[r.kind] || p.ibo - r.ibo);
  return out;
}

/** Python's round(x, 3): scale, round-half-even on the scaled value, unscale (numpy-style; an
 *  exact tie on a binary double is vanishingly rare, so this matches round() in practice). */
function roundHalfEven(x: number, nd: number): number {
  const f = 10 ** nd, y = x * f, r = Math.round(y);
  const v = Math.abs(y - Math.trunc(y)) === 0.5 ? 2 * Math.round(y / 2) : r;
  return v / f;
}

/** NBO-style second-order donor -> acceptor estimate (Hartree). A PROXY, see the file header.
 *  E2 is NaN when the gap F_aa - F_dd <= 1e-6. */
export function e2(F: Mat, xDonor: ArrayLike<number>, xAcceptor: ArrayLike<number>): { F_da: number; e_donor: number; e_acceptor: number; E2: number } {
  const n = F.n;
  const quad = (u: ArrayLike<number>, v: ArrayLike<number>): number => {
    let s = 0;
    for (let i = 0; i < n; i++) {
      let t = 0;
      for (let j = 0; j < n; j++) t += F.a[i * n + j] * v[j];
      s += u[i] * t;
    }
    return s;
  };
  const fda = quad(xDonor, xAcceptor), ed = quad(xDonor, xDonor), ea = quad(xAcceptor, xAcceptor);
  const gap = ea - ed;
  return { F_da: fda, e_donor: ed, e_acceptor: ea, E2: gap > 1e-6 ? (2 * fda * fda) / gap : NaN };
}

/** Per-atom Lowdin share of one MO (sums to 1): q_A = sum_{mu in A} (S^(1/2) c)_mu^2, normalised.
 *  S is the AO overlap in tblite order. */
export function lowdinShares(S: Mat, numbers: ArrayLike<number>, level: BasisLevel, c: ArrayLike<number>): Float64Array {
  const { half } = sqrtAndInvSqrt(S);
  const nao = half.n, nat = numbers.length;
  const aoatom = aoAtom(numbers, level);
  const q = new Float64Array(nat);
  for (let i = 0; i < nao; i++) {
    let s = 0;
    for (let t = 0; t < nao; t++) s += half.a[i * nao + t] * c[t];
    q[aoatom[i]] += s * s;
  }
  let tot = 0;
  for (let a = 0; a < nat; a++) tot += q[a];
  for (let a = 0; a < nat; a++) q[a] /= tot;
  return q;
}
