// Dense linear algebra for the browser engine, pure TypeScript, no dependencies.
// Symmetric eigensolver: Householder tridiagonalisation + implicit QL with shifts (EISPACK
// tred2/tql2, the JAMA formulation). Reference: numpy.linalg.eigh (LAPACK). Matrices here are at
// most a few hundred square (AO overlap, Fock), where this is milliseconds.
import { type Mat, mat } from './types';

/** Eigen-decomposition of a real symmetric matrix, like numpy.linalg.eigh: `w` ascending, column k
 *  of `v` is eigenvector k (v.a[i*n+k]), orthonormal. Only the symmetric content of A is used
 *  (it is read as given; pass a symmetric matrix). Eigenvector signs are arbitrary. */
export function eighSym(A: Mat): { w: Float64Array; v: Mat } {
  const n = A.n;
  if (A.m !== n) throw new Error('eighSym: matrix must be square');
  const d = new Float64Array(n);
  const e = new Float64Array(n);
  if (n === 0) return { w: d, v: mat(0, 0) };
  const V = new Float64Array(A.a); // overwritten by tred2 with the orthogonal transform
  tred2(n, V, d, e);
  // tql2 rotates pairs of eigenvector columns; store them as rows (transpose) so each rotation
  // walks contiguous memory.
  const W = new Float64Array(n * n);
  for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) W[j * n + i] = V[i * n + j];
  tql2(n, W, d, e);
  // sort ascending (selection sort, as JAMA, carrying the eigenvector rows)
  const order = Array.from({ length: n }, (_, i) => i).sort((p, q) => d[p] - d[q]);
  const w = new Float64Array(n);
  const v = mat(n, n);
  for (let k = 0; k < n; k++) {
    const src = order[k];
    w[k] = d[src];
    for (let i = 0; i < n; i++) v.a[i * n + k] = W[src * n + i];
  }
  return { w, v };
}

function tred2(n: number, V: Float64Array, d: Float64Array, e: Float64Array): void {
  for (let j = 0; j < n; j++) d[j] = V[(n - 1) * n + j];
  for (let i = n - 1; i > 0; i--) {
    let scale = 0, h = 0;
    for (let k = 0; k < i; k++) scale += Math.abs(d[k]);
    if (scale === 0) {
      e[i] = d[i - 1];
      for (let j = 0; j < i; j++) {
        d[j] = V[(i - 1) * n + j];
        V[i * n + j] = 0;
        V[j * n + i] = 0;
      }
    } else {
      for (let k = 0; k < i; k++) { d[k] /= scale; h += d[k] * d[k]; }
      let f = d[i - 1];
      let g = Math.sqrt(h);
      if (f > 0) g = -g;
      e[i] = scale * g;
      h -= f * g;
      d[i - 1] = f - g;
      for (let j = 0; j < i; j++) e[j] = 0;
      for (let j = 0; j < i; j++) {
        f = d[j];
        V[j * n + i] = f;
        g = e[j] + V[j * n + j] * f;
        for (let k = j + 1; k <= i - 1; k++) {
          g += V[k * n + j] * d[k];
          e[k] += V[k * n + j] * f;
        }
        e[j] = g;
      }
      f = 0;
      for (let j = 0; j < i; j++) { e[j] /= h; f += e[j] * d[j]; }
      const hh = f / (h + h);
      for (let j = 0; j < i; j++) e[j] -= hh * d[j];
      for (let j = 0; j < i; j++) {
        f = d[j]; g = e[j];
        for (let k = j; k <= i - 1; k++) V[k * n + j] -= f * e[k] + g * d[k];
        d[j] = V[(i - 1) * n + j];
        V[i * n + j] = 0;
      }
    }
    d[i] = h;
  }
  for (let i = 0; i < n - 1; i++) {
    V[(n - 1) * n + i] = V[i * n + i];
    V[i * n + i] = 1;
    const h = d[i + 1];
    if (h !== 0) {
      for (let k = 0; k <= i; k++) d[k] = V[k * n + i + 1] / h;
      for (let j = 0; j <= i; j++) {
        let g = 0;
        for (let k = 0; k <= i; k++) g += V[k * n + i + 1] * V[k * n + j];
        for (let k = 0; k <= i; k++) V[k * n + j] -= g * d[k];
      }
    }
    for (let k = 0; k <= i; k++) V[k * n + i + 1] = 0;
  }
  for (let j = 0; j < n; j++) { d[j] = V[(n - 1) * n + j]; V[(n - 1) * n + j] = 0; }
  V[(n - 1) * n + n - 1] = 1;
  e[0] = 0;
}

/** W holds eigenvectors as ROWS (W[i*n+k] = component k of vector i). */
function tql2(n: number, W: Float64Array, d: Float64Array, e: Float64Array): void {
  for (let i = 1; i < n; i++) e[i - 1] = e[i];
  e[n - 1] = 0;
  let f = 0, tst1 = 0;
  const eps = Math.pow(2, -52);
  for (let l = 0; l < n; l++) {
    tst1 = Math.max(tst1, Math.abs(d[l]) + Math.abs(e[l]));
    let m = l;
    while (m < n) {
      if (Math.abs(e[m]) <= eps * tst1) break;
      m++;
    }
    if (m > l) {
      let iter = 0;
      do {
        if (++iter > 200) throw new Error('eighSym: QL iteration did not converge');
        let g = d[l];
        let p = (d[l + 1] - g) / (2 * e[l]);
        let r = Math.hypot(p, 1);
        if (p < 0) r = -r;
        d[l] = e[l] / (p + r);
        d[l + 1] = e[l] * (p + r);
        const dl1 = d[l + 1];
        let h = g - d[l];
        for (let i = l + 2; i < n; i++) d[i] -= h;
        f += h;
        p = d[m];
        let c = 1, c2 = c, c3 = c;
        const el1 = e[l + 1];
        let s = 0, s2 = 0;
        for (let i = m - 1; i >= l; i--) {
          c3 = c2; c2 = c; s2 = s;
          g = c * e[i];
          h = c * p;
          r = Math.hypot(p, e[i]);
          e[i + 1] = s * r;
          s = e[i] / r;
          c = p / r;
          p = c * d[i] - s * g;
          d[i + 1] = h + s * (c * g + s * d[i]);
          const ri = i * n, rj = (i + 1) * n;
          for (let k = 0; k < n; k++) {
            const hk = W[rj + k];
            const wi = W[ri + k];
            W[rj + k] = s * wi + c * hk;
            W[ri + k] = c * wi - s * hk;
          }
        }
        p = (-s * s2 * c3 * el1 * e[l]) / dl1;
        e[l] = s * p;
        d[l] = c * p;
      } while (Math.abs(e[l]) > eps * tst1);
    }
    d[l] += f;
    e[l] = 0;
  }
}

export function identity(n: number): Mat {
  const I = mat(n, n);
  for (let i = 0; i < n; i++) I.a[i * n + i] = 1;
  return I;
}

export function transpose(A: Mat): Mat {
  const T = mat(A.m, A.n);
  for (let i = 0; i < A.n; i++) for (let j = 0; j < A.m; j++) T.a[j * A.n + i] = A.a[i * A.m + j];
  return T;
}

/** A B (i-k-j loop order: inner loop contiguous in B and C). */
export function matmul(A: Mat, B: Mat): Mat {
  if (A.m !== B.n) throw new Error(`matmul: ${A.n}x${A.m} times ${B.n}x${B.m}`);
  const { n } = A, m = B.m, K = A.m;
  const C = mat(n, m);
  const a = A.a, b = B.a, c = C.a;
  for (let i = 0; i < n; i++) {
    const ci = i * m;
    for (let k = 0; k < K; k++) {
      const aik = a[i * K + k];
      if (aik === 0) continue;
      const bk = k * m;
      for (let j = 0; j < m; j++) c[ci + j] += aik * b[bk + j];
    }
  }
  return C;
}

/** A^T B. */
export function matmulTN(A: Mat, B: Mat): Mat {
  if (A.n !== B.n) throw new Error(`matmulTN: ${A.n}x${A.m}^T times ${B.n}x${B.m}`);
  const n = A.m, m = B.m, K = A.n;
  const C = mat(n, m);
  const a = A.a, b = B.a, c = C.a;
  for (let k = 0; k < K; k++) {
    const bk = k * m;
    for (let i = 0; i < n; i++) {
      const aki = a[k * n + i];
      if (aki === 0) continue;
      const ci = i * m;
      for (let j = 0; j < m; j++) c[ci + j] += aki * b[bk + j];
    }
  }
  return C;
}

/** A B^T (row-row dot products, both contiguous). */
export function matmulNT(A: Mat, B: Mat): Mat {
  if (A.m !== B.m) throw new Error(`matmulNT: ${A.n}x${A.m} times ${B.n}x${B.m}^T`);
  const n = A.n, m = B.n, K = A.m;
  const C = mat(n, m);
  const a = A.a, b = B.a, c = C.a;
  for (let i = 0; i < n; i++) {
    const ai = i * K;
    for (let j = 0; j < m; j++) {
      const bj = j * K;
      let s = 0;
      for (let k = 0; k < K; k++) s += a[ai + k] * b[bj + k];
      c[i * m + j] = s;
    }
  }
  return C;
}

export function matvec(A: Mat, x: ArrayLike<number>): Float64Array {
  const y = new Float64Array(A.n);
  for (let i = 0; i < A.n; i++) {
    let s = 0;
    const r = i * A.m;
    for (let j = 0; j < A.m; j++) s += A.a[r + j] * x[j];
    y[i] = s;
  }
  return y;
}

/** x^T A. */
export function vecMat(x: ArrayLike<number>, A: Mat): Float64Array {
  const y = new Float64Array(A.m);
  for (let i = 0; i < A.n; i++) {
    const xi = x[i];
    if (xi === 0) continue;
    const r = i * A.m;
    for (let j = 0; j < A.m; j++) y[j] += xi * A.a[r + j];
  }
  return y;
}

export function dot(x: ArrayLike<number>, y: ArrayLike<number>): number {
  let s = 0;
  for (let i = 0; i < x.length; i++) s += x[i] * y[i];
  return s;
}

function fromEig(w: Float64Array, v: Mat, f: (w: number) => number): Mat {
  const n = v.n;
  const vs = mat(n, n); // V diag(f(w))
  for (let k = 0; k < n; k++) {
    const fk = f(w[k]);
    for (let i = 0; i < n; i++) vs.a[i * n + k] = v.a[i * n + k] * fk;
  }
  return matmulNT(vs, v);
}

/** V diag(f(w)) V^T. */
export function symFunction(A: Mat, f: (w: number) => number): Mat {
  const { w, v } = eighSym(A);
  return fromEig(w, v, f);
}

/** S^(1/2) as integrals.orth_basis computes it: v diag(sqrt(w)) v^T. No clipping of negative
 *  eigenvalues (same as the reference): a non-positive-definite input gives NaN. */
export function sqrtmSym(A: Mat): Mat {
  return symFunction(A, Math.sqrt);
}

/** S^(-1/2) = v diag(1/sqrt(w)) v^T. */
export function invSqrtmSym(A: Mat): Mat {
  return symFunction(A, (x) => 1 / Math.sqrt(x));
}

/** Both from one diagonalisation. */
export function sqrtAndInvSqrt(A: Mat): { half: Mat; mhalf: Mat } {
  const { w, v } = eighSym(A);
  return { half: fromEig(w, v, Math.sqrt), mhalf: fromEig(w, v, (x) => 1 / Math.sqrt(x)) };
}
