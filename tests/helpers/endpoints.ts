// Shared by the endpoint tests: replay a recorded request through handlePost and compare the
// response with the Python server's, key by key, with tolerances that follow the rounding the
// server applied (tools/goldens/endpoints.py records the requests and responses).
import { expect } from 'vitest';
import { handlePost } from '../../app/src/engine/handlers';
import type { SurfaceMesh } from '../../app/src/engine/isosurface';

export function meshSummary(m: SurfaceMesh | null) {
  if (!m) return null;
  const v = m.vertices, f = m.faces;
  let area = 0;
  for (let t = 0; t < f.length; t += 3) {
    const a = f[t] * 3, b = f[t + 1] * 3, c = f[t + 2] * 3;
    const ux = v[b] - v[a], uy = v[b + 1] - v[a + 1], uz = v[b + 2] - v[a + 2];
    const wx = v[c] - v[a], wy = v[c + 1] - v[a + 1], wz = v[c + 2] - v[a + 2];
    const cx = uy * wz - uz * wy, cy = uz * wx - ux * wz, cz = ux * wy - uy * wx;
    area += 0.5 * Math.hypot(cx, cy, cz);
  }
  return { n_vertices: v.length / 3, n_faces: f.length / 3, area };
}

/** Absolute tolerance for a numeric field, by the key it sits under (rounding the server applied
 *  plus one unit in the last printed digit, because the two sides may round the same 1e-9 apart). */
function tolFor(key: string): number {
  if (/^seconds/.test(key)) return Infinity;
  if (key === 'energy_hartree' || key === 'energy_gfn1') return 1e-8;
  if (['F_da_kcal', 'E2_kcal'].includes(key)) return 1.01e-2;
  if (['orbital_energies_ev', 'charges', 'atom_share'].includes(key)) return 1.01e-4;
  if (['energy_ev', 'overlap', 'occupation', 'order', 'e_donor_ev', 'e_acceptor_ev', 'pol', 'centroid', 'top'].includes(key)) return 1.01e-3;
  return 1e-6;
}

/** Molden text: identical, except that each MO's coefficients may differ by an overall sign (the
 *  eigensolver's choice, not physics; the Python tblite and the wasm build do not agree on it) and
 *  Ene= by 2e-8 Eh. Everything outside the [MO] coefficient lines must match exactly. */
export function moldenEqual(got: string, want: string): void {
  const g = got.split('\n'), w = want.split('\n');
  expect(g.length, 'molden line count').toBe(w.length);
  let sign = 1;
  for (let i = 0; i < w.length; i++) {
    if (g[i] === w[i]) {
      if (/^Sym=/.test(w[i])) sign = 0; // a new MO block starts: the sign is decided on its first nonzero coefficient
      continue;
    }
    const e = /^Ene= (\S+)/.exec(w[i]);
    if (e) {
      expect(Math.abs(parseFloat(g[i].slice(5)) - parseFloat(e[1])), `line ${i + 1}`).toBeLessThan(2e-8);
      continue;
    }
    const gc = /^\s*(\d+)\s+(\S+)$/.exec(g[i]), wc = /^\s*(\d+)\s+(\S+)$/.exec(w[i]);
    expect(gc && wc && gc[1] === wc[1], `molden line ${i + 1}: ${g[i]} vs ${w[i]}`).toBeTruthy();
    const a = parseFloat(gc![2]), b = parseFloat(wc![2]);
    if (sign === 0) sign = Math.sign(a * b) || 1;
    expect(Math.abs(a - sign * b), `molden line ${i + 1}`).toBeLessThan(2e-6);
  }
}

export interface Dev { path: string; got: number; want: number }

export function compare(got: any, want: any, path: string, key: string, devs: Dev[]): void {
  if (want === null || typeof want !== 'object') {
    if (typeof want === 'number') {
      expect(typeof got, path).toBe('number');
      const tol = tolFor(key);
      if (Number.isFinite(tol)) expect(Math.abs(got - want), `${path}: ${got} vs ${want}`).toBeLessThanOrEqual(tol);
      if (got !== want && !/^seconds/.test(key)) devs.push({ path, got, want });
    } else {
      expect(got, path).toEqual(want);
    }
    return;
  }
  if (Array.isArray(want)) {
    expect(Array.isArray(got) || ArrayBuffer.isView(got), `${path} is an array`).toBe(true);
    expect(got.length, `${path} length`).toBe(want.length);
    want.forEach((w, i) => compare(got[i], w, `${path}[${i}]`, key, devs));
    return;
  }
  expect(Object.keys(got).sort(), `${path} keys`).toEqual(Object.keys(want).sort());
  for (const k of Object.keys(want)) compare(got[k], want[k], `${path}.${k}`, k, devs);
}

/** Mesh counts within 2% and area within 0.5% (marching.ts is not skimage's Lewiner tables). */
export function compareMesh(got: SurfaceMesh | null, want: { n_vertices: number; n_faces: number; area: number } | null, path: string): void {
  if (want === null) {
    expect(got, path).toBeNull();
    return;
  }
  const g = meshSummary(got);
  expect(g, path).not.toBeNull();
  expect(Math.abs(g!.n_vertices - want.n_vertices) / want.n_vertices, `${path} vertices ${g!.n_vertices} vs ${want.n_vertices}`).toBeLessThan(0.02);
  expect(Math.abs(g!.n_faces - want.n_faces) / want.n_faces, `${path} faces ${g!.n_faces} vs ${want.n_faces}`).toBeLessThan(0.02);
  expect(Math.abs(g!.area - want.area) / want.area, `${path} area ${g!.area} vs ${want.area}`).toBeLessThan(0.005);
}

/** Replay one recorded step. Returns the TS response (undefined for a recorded error, which must
 *  raise an Error whose message contains the server's). */
export async function replay(step: any, devs: Dev[], tag = ''): Promise<any> {
  const where = `${tag}${step.path} ${step.body?.label ?? ''}`;
  if (step.error) {
    await expect(handlePost(step.path, step.body), where).rejects.toThrow(step.error.message);
    return undefined;
  }
  const got = await handlePost(step.path, step.body);
  const want = step.response;
  if (step.path === '/api/export' && step.body.fmt === 'molden') {
    moldenEqual(got, want);
    return got;
  }
  if (step.path === '/api/orbital') {
    compareMesh(got.positive, want.positive, `${where} positive`);
    compareMesh(got.negative, want.negative, `${where} negative`);
    const { positive: _p, negative: _n, ...g } = got;
    const { positive: _wp, negative: _wn, ...w } = want;
    compare(g, w, where, '', devs);
  } else {
    compare(got, want, where, '', devs);
  }
  return got;
}
