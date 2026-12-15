// Orbital isosurfaces: port of live.isosurfaces, live._grid_blocks and live._mesh.
//
// Meshes come back as typed arrays (Float32Array vertices and normals in Angstrom, Uint32Array
// faces) instead of the server's base64 strings; viewer.setSurface accepts both. The grid and
// spacing are the reference's (spacing in Bohr), the marching cubes is marching.ts (a deliberate
// re-implementation, see its header: vertex sets match skimage, triangulation inside a cube may not).

import { BOHR_TO_ANGSTROM } from './elements';
import { aoMatrix, csrMatVec, gridAround, moOnGridFast, type Csr, type Grid } from './basis';
import { marchingCubes } from './marching';
import type { BasisLevel } from './types';

export interface SurfaceMesh {
  vertices: Float32Array; // 3 per vertex, Angstrom
  normals: Float32Array; // unit; as live._mesh leaves them: pointing toward higher values (into a positive lobe)
  faces: Uint32Array; // 3 per triangle
}

export interface IsosurfaceResult {
  positive: SurfaceMesh | null;
  negative: SurfaceMesh | null;
  grid: { shape: number[]; spacing_bohr: number };
  seconds_grid: number;
  seconds_mesh: number;
}

export interface IsoOptions {
  iso?: number;
  spacing?: number;
  maxPoints?: number;
  pad?: number;
}

const now = (): number => (typeof performance !== 'undefined' ? performance.now() : Date.now());
const round3 = (x: number): number => Math.round(x * 1e3) / 1e3;

/** live._mesh: marching cubes at `level`, vertices shifted by the grid origin and converted
 *  Bohr -> Angstrom, normals negated exactly as live._mesh does. (Its comment says the result points
 *  outward from the positive region; skimage's 'ascent' normals already do, so the negation makes
 *  them point into it. Reproduced for parity; the viewer renders DoubleSide.) */
export function meshOf(values: Float32Array | Float64Array, level: number, grid: Grid): SurfaceMesh | null {
  let vmax = -Infinity;
  for (let i = 0; i < values.length; i++) if (values[i] > vmax) vmax = values[i];
  if (vmax < level) return null;
  let m;
  try {
    m = marchingCubes(values, grid.shape, level, grid.spacing);
  } catch {
    return null;
  }
  if (!m) return null;
  const v = m.vertices, n = m.normals;
  for (let i = 0; i < v.length; i += 3) {
    for (let k = 0; k < 3; k++) {
      v[i + k] = (v[i + k] + grid.origin[k]) * BOHR_TO_ANGSTROM;
      n[i + k] = -n[i + k];
    }
  }
  return { vertices: v, normals: n, faces: m.faces };
}

interface CacheEntry {
  grid: Grid;
  A: Csr | null; // null: seen once, the matrix is built on the second request
}
const AO = new Map<string, CacheEntry>();

/** Drop the AO-matrix cache (tests; a basis or geometry change makes entries unreachable anyway). */
export function clearGridCache(): void {
  AO.clear();
}

/** Cache occupancy (tests): entries, and how many already hold the AO matrix. */
export function gridCacheInfo(): { size: number; withMatrix: number } {
  return { size: AO.size, withMatrix: [...AO.values()].filter((e) => e.A !== null).length };
}

/** live._grid_blocks: the grid, plus a sparse AO-on-grid matrix once the same geometry is asked
 *  for twice. Switching orbitals at a fixed geometry is then a matrix-vector product; a drag asks
 *  for each geometry once, so it keeps the cheaper direct evaluation. 4 entries, oldest dropped. */
function gridBlocks(
  numbers: ArrayLike<number>,
  coords: ArrayLike<ArrayLike<number>>,
  level: BasisLevel,
  pad: number,
  spacing: number,
  maxPoints: number,
): { grid: Grid; A: Csr | null } {
  const rounded = Array.from(coords, (p) => [p[0], p[1], p[2]].map((x) => Math.round(x * 1e6) / 1e6));
  const key = JSON.stringify([level, Array.from(numbers), rounded, pad, spacing, maxPoints]);
  const grid = gridAround(coords, { pad, spacing, maxPoints });
  let e = AO.get(key);
  if (!e) {
    while (AO.size >= 4) AO.delete(AO.keys().next().value as string);
    AO.set(key, { grid, A: null });
    return { grid, A: null };
  }
  if (e.A === null) e.A = aoMatrix(numbers, coords, grid, level);
  return { grid, A: e.A };
}

/** live.isosurfaces: positive and negative lobes of one MO (AO coefficients `coeffs`) at +-iso. */
export function isosurfaces(
  numbers: ArrayLike<number>,
  coords: ArrayLike<ArrayLike<number>>,
  coeffs: Float64Array,
  level: BasisLevel,
  opts: IsoOptions = {},
): IsosurfaceResult {
  const { iso = 0.05, spacing = 0.3, maxPoints = 72, pad = 5.0 } = opts;
  const t0 = now();
  const { grid, A } = gridBlocks(numbers, coords, level, pad, spacing, maxPoints);
  const vals: Float32Array | Float64Array = A === null ? moOnGridFast(numbers, coords, coeffs, grid, level) : csrMatVec(A, coeffs);
  const t1 = now();
  const neg = new (vals instanceof Float32Array ? Float32Array : Float64Array)(vals.length);
  for (let i = 0; i < vals.length; i++) neg[i] = -vals[i];
  const out: IsosurfaceResult = {
    positive: meshOf(vals, iso, grid),
    negative: meshOf(neg, iso, grid),
    grid: { shape: [...grid.shape], spacing_bohr: grid.spacing },
    seconds_grid: round3((t1 - t0) / 1000),
    seconds_mesh: round3((now() - t1) / 1000),
  };
  return out;
}
