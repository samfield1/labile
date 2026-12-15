// Marching cubes for the orbital isosurfaces. Reference: skimage.measure.marching_cubes (Lewiner)
// as called by live._mesh: gradient_direction="ascent", spacing=(s,s,s).
//
// DEVIATION from the reference (deliberate): not the Lewiner 2003 tables. Each cube's surface is
// built from the 12 edge crossings by tracing the closed loops that the face contours form, with
// the asymptotic decider resolving ambiguous faces (decided from face data only, so neighbouring
// cubes always agree and the mesh is watertight), then fan-triangulating each loop. Consequences:
//  - every vertex is an edge crossing at the same linear-interpolation position skimage uses, so
//    the vertex set is the skimage set except where Lewiner adds interior (centre) vertices for a
//    few ambiguous cube configurations;
//  - triangulation inside a cube differs from Lewiner's for loops longer than 3 (area differs at
//    the 1e-3 level), and interior ambiguities may be joined differently (rare topology
//    difference, both valid).
// Conventions matched to skimage "ascent" (checked empirically): triangle winding gives a
// right-handed normal pointing toward decreasing values; vertex normals are the unit negative
// gradient (central differences in index space, interpolated along the edge), so they point the
// same way. The caller (live.py's _mesh) negates normals and shifts by the grid origin.

export interface Mesh {
  vertices: Float32Array;
  normals: Float32Array;
  faces: Uint32Array;
}

// Corner c = dx + 2 dy + 4 dz. Edges: 0-3 along x, 4-7 along y, 8-11 along z.
const EDGE_CORNERS: [number, number][] = [
  [0, 1], [2, 3], [4, 5], [6, 7],
  [0, 2], [1, 3], [4, 6], [5, 7],
  [0, 4], [1, 5], [2, 6], [3, 7],
];
// Face corner cycles (adjacent corners in each pair differ in one bit).
const FACES: number[][] = [
  [0, 2, 6, 4], [1, 3, 7, 5], [0, 1, 5, 4], [2, 3, 7, 6], [0, 1, 3, 2], [4, 5, 7, 6],
];
const EDGE_OF = new Int8Array(64).fill(-1);
EDGE_CORNERS.forEach(([a, b], e) => { EDGE_OF[a * 8 + b] = e; EDGE_OF[b * 8 + a] = e; });
// per face: its 4 edges in cycle order (edge k joins corner k and k+1)
const FACE_EDGES = FACES.map((f) => f.map((c, k) => EDGE_OF[c * 8 + f[(k + 1) % 4]]));
const CDX = [0, 1, 0, 1, 0, 1, 0, 1], CDY = [0, 0, 1, 1, 0, 0, 1, 1], CDZ = [0, 0, 0, 0, 1, 1, 1, 1];

export function marchingCubes(
  values: Float32Array | Float64Array,
  shape: [number, number, number],
  level: number,
  spacing: number | [number, number, number],
): Mesh | null {
  const [nx, ny, nz] = shape;
  if (values.length !== nx * ny * nz) throw new Error('marchingCubes: shape does not match values');
  const sp: [number, number, number] = typeof spacing === 'number' ? [spacing, spacing, spacing] : spacing;
  // Mirrors `if values.max() < level: return None`; skimage also raises (-> None) if level is
  // below the minimum.
  let vmax = -Infinity, vmin = Infinity;
  for (let i = 0; i < values.length; i++) { const x = values[i]; if (x > vmax) vmax = x; if (x < vmin) vmin = x; }
  if (vmax < level || vmin > level || nx < 2 || ny < 2 || nz < 2) return null;

  const sy = nz, sx = ny * nz; // strides
  const cornerOff = new Int32Array(8);
  for (let c = 0; c < 8; c++) cornerOff[c] = CDX[c] * sx + CDY[c] * sy + CDZ[c];
  // global vertex id per (grid point, axis); axis 0=x 1=y 2=z
  const vid = new Int32Array(nx * ny * nz * 3).fill(-1);
  let vpos: number[] = [];
  let vnorm: number[] = [];
  const faces: number[] = [];

  const f = new Float64Array(8);
  const inside = new Uint8Array(8);
  const edgeVid = new Int32Array(12);
  const adj = new Int8Array(24); // per edge: 2 neighbours
  const adjN = new Uint8Array(12);
  const used = new Uint8Array(12);
  const loop: number[] = [];

  const grad = (i: number, j: number, k: number, out: number[], o: number) => {
    const g = (a: number, b: number, c: number) => values[a * sx + b * sy + c];
    const i0 = i > 0 ? i - 1 : i, i1 = i < nx - 1 ? i + 1 : i;
    const j0 = j > 0 ? j - 1 : j, j1 = j < ny - 1 ? j + 1 : j;
    const k0 = k > 0 ? k - 1 : k, k1 = k < nz - 1 ? k + 1 : k;
    out[o] = (g(i1, j, k) - g(i0, j, k)) / (i1 - i0);
    out[o + 1] = (g(i, j1, k) - g(i, j0, k)) / (j1 - j0);
    out[o + 2] = (g(i, j, k1) - g(i, j, k0)) / (k1 - k0);
  };
  const g0: number[] = [0, 0, 0, 0, 0, 0];

  const vertexFor = (e: number, ci: number, cj: number, ck: number): number => {
    const [a, b] = EDGE_CORNERS[e];
    const ia = ci + CDX[a], ja = cj + CDY[a], ka = ck + CDZ[a];
    const axis = e >> 2;
    const key = ((ia * ny + ja) * nz + ka) * 3 + axis;
    let id = vid[key];
    if (id >= 0) return id;
    id = vpos.length / 3;
    vid[key] = id;
    const fa = f[a], fb = f[b];
    // f holds value - level
    const t = fb === fa ? 0.5 : -fa / (fb - fa);
    const p = [ia, ja, ka];
    p[axis] += t;
    vpos.push(p[0] * sp[0], p[1] * sp[1], p[2] * sp[2]);
    // normal: -(gradient), interpolated between the two edge endpoints
    const ib = ci + CDX[b], jb = cj + CDY[b], kb = ck + CDZ[b];
    grad(ia, ja, ka, g0, 0);
    grad(ib, jb, kb, g0, 3);
    let nxv = -((1 - t) * g0[0] + t * g0[3]);
    let nyv = -((1 - t) * g0[1] + t * g0[4]);
    let nzv = -((1 - t) * g0[2] + t * g0[5]);
    const len = Math.hypot(nxv, nyv, nzv);
    if (len > 0) { nxv /= len; nyv /= len; nzv /= len; }
    vnorm.push(nxv, nyv, nzv);
    return id;
  };

  for (let i = 0; i < nx - 1; i++) {
    for (let j = 0; j < ny - 1; j++) {
      for (let k = 0; k < nz - 1; k++) {
        const base = i * sx + j * sy + k;
        let mask = 0;
        for (let c = 0; c < 8; c++) {
          const x = values[base + cornerOff[c]];
          f[c] = x - level;
          inside[c] = x >= level ? 1 : 0;
          mask |= inside[c] << c;
        }
        if (mask === 0 || mask === 255) continue;

        adjN.fill(0);
        for (let fi = 0; fi < 6; fi++) {
          const fc = FACES[fi], fe = FACE_EDGES[fi];
          const cross: number[] = [];
          for (let q = 0; q < 4; q++) if (inside[fc[q]] !== inside[fc[(q + 1) % 4]]) cross.push(q);
          if (cross.length === 2) {
            link(fe[cross[0]], fe[cross[1]]);
          } else if (cross.length === 4) {
            const f0 = f[fc[0]], f1 = f[fc[1]], f2 = f[fc[2]], f3 = f[fc[3]];
            // asymptotic decider: value at the bilinear saddle; >= 0 means the inside corners join
            const s = (f0 * f2 - f1 * f3) / (f0 + f2 - f1 - f3);
            const insideJoined = s >= 0;
            // cut off the corners of the minority side: segments around corners with state != joined side
            for (let q = 0; q < 4; q++) {
              const isIn = inside[fc[q]] === 1;
              if (isIn !== insideJoined) link(fe[(q + 3) % 4], fe[q]);
            }
          }
        }
        // direction of increasing value at the cube centre (index space)
        let gx = 0, gy = 0, gz = 0;
        for (let c = 0; c < 8; c++) {
          gx += f[c] * (CDX[c] ? 1 : -1);
          gy += f[c] * (CDY[c] ? 1 : -1);
          gz += f[c] * (CDZ[c] ? 1 : -1);
        }
        used.fill(0);
        for (let e0 = 0; e0 < 12; e0++) {
          if (adjN[e0] === 0 || used[e0]) continue;
          loop.length = 0;
          let prev = -1, cur = e0;
          while (!used[cur]) {
            used[cur] = 1;
            loop.push(cur);
            const a = adj[cur * 2], b = adj[cur * 2 + 1];
            const nxt = a !== prev && !used[a] ? a : !used[b] ? b : -1;
            prev = cur;
            if (nxt < 0) break;
            cur = nxt;
          }
          if (loop.length < 3) continue;
          for (let q = 0; q < loop.length; q++) edgeVid[loop[q]] = vertexFor(loop[q], i, j, k);
          // Newell normal of the loop (index space); wind so it points to decreasing values
          let wx = 0, wy = 0, wz = 0;
          for (let q = 0; q < loop.length; q++) {
            const p = edgeVid[loop[q]] * 3, r = edgeVid[loop[(q + 1) % loop.length]] * 3;
            const px = vpos[p] / sp[0], py = vpos[p + 1] / sp[1], pz = vpos[p + 2] / sp[2];
            const rx = vpos[r] / sp[0], ry = vpos[r + 1] / sp[1], rz = vpos[r + 2] / sp[2];
            wx += (py - ry) * (pz + rz);
            wy += (pz - rz) * (px + rx);
            wz += (px - rx) * (py + ry);
          }
          if (wx * gx + wy * gy + wz * gz > 0) loop.reverse();
          const v0 = edgeVid[loop[0]];
          for (let q = 1; q < loop.length - 1; q++) faces.push(v0, edgeVid[loop[q]], edgeVid[loop[q + 1]]);
        }
      }
    }
  }
  if (vpos.length === 0) return null;
  const out: Mesh = {
    vertices: Float32Array.from(vpos),
    normals: Float32Array.from(vnorm),
    faces: Uint32Array.from(faces),
  };
  vpos = vnorm = [];
  return out;

  function link(a: number, b: number): void {
    adj[a * 2 + adjN[a]++] = b;
    adj[b * 2 + adjN[b]++] = a;
  }
}
