import { describe, expect, it } from 'vitest';
import { golden } from '../helpers/golden';
import { marchingCubes } from '../../app/src/engine/marching';

interface G { label: string; level: number; spacing: number[]; shape: [number, number, number]; n_vertices: number; n_faces: number; area: number;
  values: string | null; values_of?: string; negate?: boolean; vertices: string; faces: string; normals: string }
const gs = golden<G[]>('numeric/marching.json');

function b64(s: string): ArrayBuffer {
  const b = Buffer.from(s, 'base64');
  return b.buffer.slice(b.byteOffset, b.byteOffset + b.byteLength);
}
function valuesOf(g: G): Float32Array {
  if (g.values) return new Float32Array(b64(g.values));
  const src = new Float32Array(b64(gs.find((x) => x.label === g.values_of)!.values!));
  return g.negate ? src.map((x) => -x) : src;
}
function area(v: Float32Array, f: Uint32Array): number {
  let a = 0;
  for (let t = 0; t < f.length; t += 3) {
    const p = f[t] * 3, q = f[t + 1] * 3, r = f[t + 2] * 3;
    const ax = v[p] - v[q], ay = v[p + 1] - v[q + 1], az = v[p + 2] - v[q + 2];
    const bx = v[p] - v[r], by = v[p + 1] - v[r + 1], bz = v[p + 2] - v[r + 2];
    a += Math.hypot(ay * bz - az * by, az * bx - ax * bz, ax * by - ay * bx) / 2;
  }
  return a;
}

describe('marchingCubes vs skimage (gradient_direction="ascent")', () => {
  for (const g of gs) {
    it(g.label, () => {
      const t0 = performance.now();
      const m = marchingCubes(valuesOf(g), g.shape, g.level, g.spacing as [number, number, number])!;
      const ms = performance.now() - t0;
      expect(m).not.toBeNull();
      const nv = m.vertices.length / 3;
      expect(Math.abs(nv - g.n_vertices) / g.n_vertices).toBeLessThan(0.02);
      expect(Math.abs(area(m.vertices, m.faces) - g.area) / g.area).toBeLessThan(0.005);

      // every vertex within 1e-4 of a skimage vertex (they are all edge crossings)
      const rv = new Float32Array(b64(g.vertices));
      const cell = Math.max(...g.spacing) * 0.5;
      const hash = new Map<string, number[]>();
      const key = (x: number, y: number, z: number) => `${Math.floor(x / cell)},${Math.floor(y / cell)},${Math.floor(z / cell)}`;
      for (let i = 0; i < rv.length; i += 3) {
        const k = key(rv[i], rv[i + 1], rv[i + 2]);
        (hash.get(k) ?? hash.set(k, []).get(k)!).push(i);
      }
      let worst = 0, missing = 0;
      for (let i = 0; i < m.vertices.length; i += 3) {
        const x = m.vertices[i], y = m.vertices[i + 1], z = m.vertices[i + 2];
        let best = Infinity;
        for (let dx = -1; dx <= 1; dx++) for (let dy = -1; dy <= 1; dy++) for (let dz = -1; dz <= 1; dz++) {
          const l = hash.get(key(x + dx * cell, y + dy * cell, z + dz * cell));
          if (l) for (const j of l) best = Math.min(best, Math.hypot(rv[j] - x, rv[j + 1] - y, rv[j + 2] - z));
        }
        if (best > 1e-4) missing++;
        worst = Math.max(worst, best);
      }
      // Lewiner adds interior vertices in some ambiguous cubes; ours never does, so ours is a subset
      console.log(`${g.label}: verts ${nv} vs ${g.n_vertices}, faces ${m.faces.length / 3} vs ${g.n_faces}, area ${area(m.vertices, m.faces).toFixed(4)} vs ${g.area.toFixed(4)}, unmatched ${missing}, ${ms.toFixed(0)} ms`);
      expect(missing).toBe(0);

      // winding agrees with returned normals, normals unit length
      let agree = 0;
      for (let t = 0; t < m.faces.length; t += 3) {
        const p = m.faces[t] * 3, q = m.faces[t + 1] * 3, r = m.faces[t + 2] * 3;
        const ux = m.vertices[q] - m.vertices[p], uy = m.vertices[q + 1] - m.vertices[p + 1], uz = m.vertices[q + 2] - m.vertices[p + 2];
        const wx = m.vertices[r] - m.vertices[p], wy = m.vertices[r + 1] - m.vertices[p + 1], wz = m.vertices[r + 2] - m.vertices[p + 2];
        const nx = uy * wz - uz * wy, ny = uz * wx - ux * wz, nz = ux * wy - uy * wx;
        let s = 0;
        for (const v of [p, q, r]) s += nx * m.normals[v] + ny * m.normals[v + 1] + nz * m.normals[v + 2];
        if (s >= 0) agree++;
      }
      expect(agree / (m.faces.length / 3)).toBeGreaterThan(0.99);
      for (let i = 0; i < m.normals.length; i += 3) {
        expect(Math.abs(Math.hypot(m.normals[i], m.normals[i + 1], m.normals[i + 2]) - 1)).toBeLessThan(1e-5);
      }

      // normals follow skimage's (same sign convention): mean dot with the nearest reference normal
      const rn = new Float32Array(b64(g.normals));
      let dsum = 0, cnt = 0;
      for (let i = 0; i < m.vertices.length; i += 3) {
        const x = m.vertices[i], y = m.vertices[i + 1], z = m.vertices[i + 2];
        let bj = -1, best = Infinity;
        for (let dx = -1; dx <= 1; dx++) for (let dy = -1; dy <= 1; dy++) for (let dz = -1; dz <= 1; dz++) {
          const l = hash.get(key(x + dx * cell, y + dy * cell, z + dz * cell));
          if (l) for (const j of l) { const d = Math.hypot(rv[j] - x, rv[j + 1] - y, rv[j + 2] - z); if (d < best) { best = d; bj = j; } }
        }
        dsum += m.normals[i] * rn[bj] + m.normals[i + 1] * rn[bj + 1] + m.normals[i + 2] * rn[bj + 2];
        cnt++;
      }
      console.log(`${g.label}: mean normal dot ${(dsum / cnt).toFixed(4)}`);
      expect(dsum / cnt).toBeGreaterThan(0.99);
      // watertight: every edge shared by exactly two faces is not required with open boundaries,
      // but no edge may be used more than twice
      const ec = new Map<number, number>();
      const nvv = nv;
      for (let t = 0; t < m.faces.length; t += 3) for (let e = 0; e < 3; e++) {
        const a = m.faces[t + e], b = m.faces[t + (e + 1) % 3];
        const k = Math.min(a, b) * nvv + Math.max(a, b);
        ec.set(k, (ec.get(k) ?? 0) + 1);
      }
      for (const c of ec.values()) expect(c).toBeLessThanOrEqual(2);
      expect(worst).toBeLessThan(1e-4);
    });
  }

  it('returns null above the maximum and for empty fields', () => {
    const v = new Float32Array(27).fill(0.1);
    expect(marchingCubes(v, [3, 3, 3], 0.5, 0.3)).toBeNull();
    expect(marchingCubes(v, [3, 3, 3], 0.05, 0.3)).toBeNull(); // below min: skimage raises -> None
  });
});
