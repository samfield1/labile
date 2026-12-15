// GFN1-/GFN2-xTB basis functions in real space (port of src/labile/basis.py, desktop reference).
//
// AO order follows tblite: per shell, s; p as (y, z, x); d as m = -2..2, i.e.
// (sqrt3 xy, sqrt3 yz, (2z^2 - x^2 - y^2)/2, sqrt3 xz, sqrt3/2 (x^2 - y^2)).
// Design difference from Python: no hidden "current basis" context; every function takes the
// basis level explicitly. Coordinates in Angstrom on the API, Bohr inside (as the reference).

import { ANGSTROM_TO_BOHR } from './elements';
import { primNorm, shellsFor } from './shells';
import type { BasisLevel, Mat, Shell } from './types';

export interface Grid {
  origin: Float64Array; // Bohr
  spacing: number; // Bohr
  shape: [number, number, number];
}

export interface Csr {
  nrows: number;
  ncols: number;
  rowPtr: Int32Array;
  col: Int32Array;
  val: Float32Array;
}

const S3 = Math.sqrt(3.0);

/** Grid.around. Defaults are the reference's (live.py calls it with pad 5.0, maxPoints 72). */
export function gridAround(
  coordsAng: ArrayLike<ArrayLike<number>>,
  opts: { pad?: number; spacing?: number; maxPoints?: number } = {},
): Grid {
  const { pad = 4.0, spacing = 0.3, maxPoints = 90 } = opts;
  const lo = [Infinity, Infinity, Infinity];
  const hi = [-Infinity, -Infinity, -Infinity];
  for (let a = 0; a < coordsAng.length; a++) {
    for (let k = 0; k < 3; k++) {
      const v = coordsAng[a][k] * ANGSTROM_TO_BOHR;
      if (v < lo[k]) lo[k] = v;
      if (v > hi[k]) hi[k] = v;
    }
  }
  const origin = new Float64Array(3);
  const span = [0, 0, 0];
  for (let k = 0; k < 3; k++) {
    origin[k] = lo[k] - pad;
    span[k] = hi[k] + pad - origin[k];
  }
  const h = Math.max(spacing, Math.max(span[0], span[1], span[2]) / (maxPoints - 1));
  const shape = span.map((s) => Math.ceil(s / h) + 1) as [number, number, number];
  return { origin, spacing: h, shape };
}

/** Grid.points: (nx*ny*nz) x 3 flattened, meshgrid 'ij' C order (z fastest). */
export function gridPoints(grid: Grid): Float64Array {
  const [nx, ny, nz] = grid.shape;
  const out = new Float64Array(3 * nx * ny * nz);
  let p = 0;
  for (let i = 0; i < nx; i++) {
    const x = grid.origin[0] + grid.spacing * i;
    for (let j = 0; j < ny; j++) {
      const y = grid.origin[1] + grid.spacing * j;
      for (let k = 0; k < nz; k++) {
        out[p++] = x;
        out[p++] = y;
        out[p++] = grid.origin[2] + grid.spacing * k;
      }
    }
  }
  return out;
}

/** Angular parts for shell l at displacement (x, y, z) into out[0..2l]. */
function angular(l: number, x: number, y: number, z: number, out: Float64Array): void {
  if (l === 0) {
    out[0] = 1;
  } else if (l === 1) {
    out[0] = y;
    out[1] = z;
    out[2] = x;
  } else if (l === 2) {
    out[0] = S3 * x * y;
    out[1] = S3 * y * z;
    out[2] = (2 * z * z - x * x - y * y) / 2;
    out[3] = S3 * x * z;
    out[4] = (S3 / 2) * (x * x - y * y);
  } else {
    throw new Error('f functions do not occur in GFN1/GFN2 for supported elements');
  }
}

function centresBohr(coordsAng: ArrayLike<ArrayLike<number>>): Float64Array {
  const c = new Float64Array(3 * coordsAng.length);
  for (let a = 0; a < coordsAng.length; a++) for (let k = 0; k < 3; k++) c[3 * a + k] = coordsAng[a][k] * ANGSTROM_TO_BOHR;
  return c;
}

/** prim weights coefs * primNorm for a shell. */
function prefOf(sh: Shell): Float64Array {
  return Float64Array.from(sh.exps, (e, k) => sh.coefs[k] * primNorm(e, sh.l));
}

/** basis.ao_values: (npoints x nao) AO values at points (Bohr, flat 3p). */
export function aoValues(
  numbers: ArrayLike<number>,
  coordsAng: ArrayLike<ArrayLike<number>>,
  pointsBohr: Float64Array,
  level: BasisLevel,
): Mat {
  const p = pointsBohr.length / 3;
  const ctr = centresBohr(coordsAng);
  let nao = 0;
  for (let a = 0; a < numbers.length; a++) for (const sh of shellsFor(numbers[a], level)) nao += 2 * sh.l + 1;
  const out = new Float64Array(p * nao);
  const ang = new Float64Array(5);
  let col = 0;
  for (let a = 0; a < numbers.length; a++) {
    const cx = ctr[3 * a], cy = ctr[3 * a + 1], cz = ctr[3 * a + 2];
    for (const sh of shellsFor(numbers[a], level)) {
      const nf = 2 * sh.l + 1;
      const pref = prefOf(sh);
      const np = pref.length;
      for (let i = 0; i < p; i++) {
        const x = pointsBohr[3 * i] - cx, y = pointsBohr[3 * i + 1] - cy, z = pointsBohr[3 * i + 2] - cz;
        const r2 = x * x + y * y + z * z;
        let rad = 0;
        for (let q = 0; q < np; q++) rad += Math.exp(-r2 * sh.exps[q]) * pref[q];
        angular(sh.l, x, y, z, ang);
        for (let f = 0; f < nf; f++) out[i * nao + col + f] = rad * ang[f];
      }
      col += nf;
    }
  }
  return { n: p, m: nao, a: out };
}

/** basis.mo_on_grid for one MO (dense reference path), chunked over points. C order values. */
export function moOnGrid(
  numbers: ArrayLike<number>,
  coordsAng: ArrayLike<ArrayLike<number>>,
  c: Float64Array,
  grid: Grid,
  level: BasisLevel,
  chunk = 20000,
): Float64Array {
  const pts = gridPoints(grid);
  const total = pts.length / 3;
  const out = new Float64Array(total);
  for (let s = 0; s < total; s += chunk) {
    const e = Math.min(total, s + chunk);
    const ao = aoValues(numbers, coordsAng, pts.subarray(3 * s, 3 * e), level);
    for (let i = 0; i < ao.n; i++) {
      let acc = 0;
      const row = i * ao.m;
      for (let k = 0; k < ao.m; k++) acc += ao.a[row + k] * c[k];
      out[s + i] = acc;
    }
  }
  return out;
}

/** Cutoff-box index ranges of a shell (shared by mo_on_grid_fast and ao_blocks). */
function boxOf(ctr: number[], rc: number, grid: Grid): number[] | null {
  const r: number[] = [];
  for (let k = 0; k < 3; k++) {
    const lo = Math.max(0, Math.floor((ctr[k] - rc - grid.origin[k]) / grid.spacing));
    const hi = Math.min(grid.shape[k], Math.ceil((ctr[k] + rc - grid.origin[k]) / grid.spacing) + 1);
    if (hi <= lo) return null;
    r.push(lo, hi);
  }
  return r;
}

/** Per-axis tables exp(-a d^2) over [lo, hi) for each primitive, used by the separable
 *  evaluation exp(-a r^2) = exp(-a dx^2) exp(-a dy^2) exp(-a dz^2) (same value as exp(-a r2) to
 *  ~1e-16 relative; avoids an exp per point per primitive). */
function axisTables(sh: Shell, grid: Grid, k: number, lo: number, hi: number, c: number) {
  const n = hi - lo;
  const np = sh.exps.length;
  const d = new Float64Array(n);
  const e = new Float64Array(np * n);
  for (let i = 0; i < n; i++) {
    const v = grid.origin[k] + grid.spacing * (lo + i) - c;
    d[i] = v;
    for (let q = 0; q < np; q++) e[q * n + i] = Math.exp(-sh.exps[q] * v * v);
  }
  return { d, e };
}

/** Evaluate rad(r) * ang_f for a shell over its box, calling visit(ix, iy, iz, rad, x, y, z). */
function forBox(
  sh: Shell, pref: Float64Array, ctr: number[], box: number[], grid: Grid,
  visit: (ix: number, iy: number, iz: number, rad: number, x: number, y: number, z: number) => void,
): void {
  const [x0, x1, y0, y1, z0, z1] = box;
  const tx = axisTables(sh, grid, 0, x0, x1, ctr[0]);
  const ty = axisTables(sh, grid, 1, y0, y1, ctr[1]);
  const tz = axisTables(sh, grid, 2, z0, z1, ctr[2]);
  const nx = x1 - x0, ny = y1 - y0, nz = z1 - z0;
  const np = pref.length;
  const wxy = new Float64Array(np);
  for (let i = 0; i < nx; i++) {
    for (let j = 0; j < ny; j++) {
      for (let q = 0; q < np; q++) wxy[q] = pref[q] * tx.e[q * nx + i] * ty.e[q * ny + j];
      for (let k = 0; k < nz; k++) {
        let rad = 0;
        for (let q = 0; q < np; q++) rad += wxy[q] * tz.e[q * nz + k];
        visit(i, j, k, rad, tx.d[i], ty.d[j], tz.d[k]);
      }
    }
  }
}

/** basis.mo_on_grid_fast: one MO on a grid, each shell evaluated only inside its own cutoff box.
 *  Same rc formula and box rounding as the reference; values C order (i*ny + j)*nz + k. */
export function moOnGridFast(
  numbers: ArrayLike<number>,
  coordsAng: ArrayLike<ArrayLike<number>>,
  c: Float64Array,
  grid: Grid,
  level: BasisLevel,
  threshold = 1e-4,
): Float64Array {
  const ctrs = centresBohr(coordsAng);
  const [, ny, nz] = grid.shape;
  const out = new Float64Array(grid.shape[0] * ny * nz);
  let pos = 0;
  for (let a = 0; a < numbers.length; a++) {
    const ctr = [ctrs[3 * a], ctrs[3 * a + 1], ctrs[3 * a + 2]];
    for (const sh of shellsFor(numbers[a], level)) {
      const nf = 2 * sh.l + 1;
      let cmax = 0;
      for (let f = 0; f < nf; f++) cmax = Math.max(cmax, Math.abs(c[pos + f]));
      const p0 = pos;
      pos += nf;
      if (cmax < 1e-8) continue;
      let amin = Infinity;
      for (const e of sh.exps) if (e < amin) amin = e;
      const rc = Math.sqrt(Math.max(Math.log(cmax / threshold), 1.0) / amin) + 1.0;
      const box = boxOf(ctr, rc, grid);
      if (!box) continue;
      const pref = prefOf(sh);
      const [x0, , y0, , z0] = box;
      const c0 = c[p0], c1 = nf > 1 ? c[p0 + 1] : 0, c2 = nf > 1 ? c[p0 + 2] : 0, c3 = nf > 3 ? c[p0 + 3] : 0, c4 = nf > 3 ? c[p0 + 4] : 0;
      forBox(sh, pref, ctr, box, grid, (i, j, k, rad, x, y, z) => {
        let acc: number;
        if (sh.l === 0) acc = c0;
        else if (sh.l === 1) acc = c0 * y + c1 * z + c2 * x;
        else acc = c0 * (S3 * x * y) + c1 * (S3 * y * z) + c2 * ((2 * z * z - x * x - y * y) / 2) + c3 * (S3 * x * z) + c4 * ((S3 / 2) * (x * x - y * y));
        out[((x0 + i) * ny + (y0 + j)) * nz + (z0 + k)] += rad * acc;
      });
    }
  }
  return out;
}

interface Block {
  pos: number;
  nf: number;
  box: number[];
  vals: Float32Array; // nf x (box points), function-major
}

/** basis.ao_blocks: per-shell AO values in their own cutoff boxes (box radius as if |c| = cref). */
function aoBlocks(
  numbers: ArrayLike<number>, coordsAng: ArrayLike<ArrayLike<number>>, grid: Grid,
  level: BasisLevel, threshold: number, cref: number,
): Block[] {
  const ctrs = centresBohr(coordsAng);
  const blocks: Block[] = [];
  const ang = new Float64Array(5);
  let pos = 0;
  for (let a = 0; a < numbers.length; a++) {
    const ctr = [ctrs[3 * a], ctrs[3 * a + 1], ctrs[3 * a + 2]];
    for (const sh of shellsFor(numbers[a], level)) {
      const nf = 2 * sh.l + 1;
      let amin = Infinity;
      for (const e of sh.exps) if (e < amin) amin = e;
      const rc = Math.sqrt(Math.max(Math.log(cref / threshold), 1.0) / amin) + 1.0;
      const box = boxOf(ctr, rc, grid);
      if (!box) {
        pos += nf;
        continue;
      }
      const npt = (box[1] - box[0]) * (box[3] - box[2]) * (box[5] - box[4]);
      const vals = new Float32Array(nf * npt);
      const nyb = box[3] - box[2], nzb = box[5] - box[4];
      forBox(sh, prefOf(sh), ctr, box, grid, (i, j, k, rad, x, y, z) => {
        angular(sh.l, x, y, z, ang);
        const idx = (i * nyb + j) * nzb + k;
        for (let f = 0; f < nf; f++) vals[f * npt + idx] = rad * ang[f];
      });
      blocks.push({ pos, nf, box, vals });
      pos += nf;
    }
  }
  return blocks;
}

/** basis.ao_matrix: sparse (grid points x AOs) matrix of AO values (float32), keeping
 *  |v| > threshold * 1e-2; an MO on the grid is then `csrMatVec(A, c)`. Columns sorted per row. */
export function aoMatrix(
  numbers: ArrayLike<number>,
  coordsAng: ArrayLike<ArrayLike<number>>,
  grid: Grid,
  level: BasisLevel,
  threshold = 1e-4,
): Csr {
  const [, ny, nz] = grid.shape;
  const nrows = grid.shape[0] * ny * nz;
  const blocks = aoBlocks(numbers, coordsAng, grid, level, threshold, 2.0);
  let ncols = 0;
  for (let a = 0; a < numbers.length; a++) for (const sh of shellsFor(numbers[a], level)) ncols += 2 * sh.l + 1;
  const cut = Math.fround(threshold * 1e-2); // numpy compares float32 values with the float32-weak scalar
  const rowPtr = new Int32Array(nrows + 1);
  // pass 1: count per row (stored shifted by one)
  const forEach = (fn: (row: number, col: number, v: number) => void) => {
    for (const b of blocks) {
      const [x0, x1, y0, y1, z0, z1] = b.box;
      const nxb = x1 - x0, nyb = y1 - y0, nzb = z1 - z0, npt = nxb * nyb * nzb;
      for (let f = 0; f < b.nf; f++) {
        const off = f * npt;
        for (let i = 0; i < nxb; i++) {
          for (let j = 0; j < nyb; j++) {
            const rbase = ((x0 + i) * ny + (y0 + j)) * nz + z0;
            const vbase = off + (i * nyb + j) * nzb;
            for (let k = 0; k < nzb; k++) {
              const v = b.vals[vbase + k];
              if (Math.abs(v) > cut) fn(rbase + k, b.pos + f, v);
            }
          }
        }
      }
    }
  };
  forEach((row) => {
    rowPtr[row + 1]++;
  });
  for (let r = 0; r < nrows; r++) rowPtr[r + 1] += rowPtr[r];
  const nnz = rowPtr[nrows];
  const col = new Int32Array(nnz);
  const val = new Float32Array(nnz);
  const fill = rowPtr.slice(0, nrows);
  forEach((row, c, v) => {
    const d = fill[row]++;
    col[d] = c;
    val[d] = v;
  });
  return { nrows, ncols, rowPtr, col, val };
}

/** A @ c with float32 output. The reference multiplies float32 data by a float32 vector (float32
 *  accumulation in scipy); here c is rounded to float32 and sums accumulate in float64, so results
 *  agree to float32 precision, not bit for bit. */
export function csrMatVec(A: Csr, c: ArrayLike<number>): Float32Array {
  const c32 = Float32Array.from(c as ArrayLike<number>);
  const out = new Float32Array(A.nrows);
  for (let r = 0; r < A.nrows; r++) {
    let acc = 0;
    for (let p = A.rowPtr[r], e = A.rowPtr[r + 1]; p < e; p++) acc += A.val[p] * c32[A.col[p]];
    out[r] = acc;
  }
  return out;
}
