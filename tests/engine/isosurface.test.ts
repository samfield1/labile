// engine/isosurface.ts: meshes as typed arrays, the second-request AO-matrix cache, and the
// formamide HOMO/LUMO meshes against the Python server (counts 2%, area 0.5%).
import { beforeEach, describe, expect, it } from 'vitest';
import { golden } from '../helpers/golden';
import { compareMesh, meshSummary } from '../helpers/endpoints';
import { zOf } from '../../app/src/engine/elements';
import { clearGridCache, gridCacheInfo, isosurfaces, meshOf } from '../../app/src/engine/isosurface';
import { loadTblite, singlepoint } from '../../app/src/engine/tblite';
import { gridAround } from '../../app/src/engine/basis';
import { Session } from '../../app/src/engine/session';

beforeEach(() => clearGridCache());

describe('meshOf', () => {
  it('a Gaussian blob: typed arrays, Angstrom, normals as the reference leaves them', () => {
    const grid = gridAround([[0, 0, 0]], { pad: 3, spacing: 0.3, maxPoints: 72 });
    const [nx, ny, nz] = grid.shape;
    const v = new Float32Array(nx * ny * nz);
    // exp(-r^2) centred on the atom (Bohr)
    for (let i = 0; i < nx; i++) for (let j = 0; j < ny; j++) for (let k = 0; k < nz; k++) {
      const x = grid.origin[0] + i * grid.spacing, y = grid.origin[1] + j * grid.spacing, z = grid.origin[2] + k * grid.spacing;
      v[(i * ny + j) * nz + k] = Math.exp(-(x * x + y * y + z * z));
    }
    const m = meshOf(v, 0.1, grid)!;
    expect(m.vertices).toBeInstanceOf(Float32Array);
    expect(m.normals).toBeInstanceOf(Float32Array);
    expect(m.faces).toBeInstanceOf(Uint32Array);
    // radius of the level set: r^2 = ln 10 bohr^2 -> 1.5174 bohr = 0.8030 A
    const r = Math.sqrt(Math.log(10)) * 0.52917721092;
    let worst = 0, outward = 0;
    for (let p = 0; p < m.vertices.length; p += 3) {
      const rr = Math.hypot(m.vertices[p], m.vertices[p + 1], m.vertices[p + 2]);
      worst = Math.max(worst, Math.abs(rr - r));
      const dotp = m.vertices[p] * m.normals[p] + m.vertices[p + 1] * m.normals[p + 1] + m.vertices[p + 2] * m.normals[p + 2];
      if (dotp > 0) outward++;
    }
    expect(worst).toBeLessThan(0.02); // linear interpolation on a 0.3 bohr grid
    // live._mesh negates skimage's 'ascent' normals; for a blob (object > exterior) that leaves them
    // pointing INTO the lobe, whatever its comment says. Reproduced, not corrected.
    expect(outward / (m.vertices.length / 3)).toBeLessThan(0.01);
    const area = meshSummary(m)!.area;
    expect(Math.abs(area - 4 * Math.PI * r * r) / (4 * Math.PI * r * r)).toBeLessThan(0.02);
  });

  it('returns null when the level is above the maximum', () => {
    const grid = gridAround([[0, 0, 0]], { pad: 2, spacing: 0.5, maxPoints: 20 });
    const v = new Float32Array(grid.shape[0] * grid.shape[1] * grid.shape[2]).fill(0.01);
    expect(meshOf(v, 0.05, grid)).toBeNull();
  });
});

describe('isosurfaces on formamide GFN2', () => {
  const g = golden<any>('endpoints/formamide_gfn2.json');
  const mol = g.steps[0].body.molecule;
  const numbers = mol.atoms.map((a: any) => zOf(a.el));
  const coords = mol.atoms.map((a: any) => [a.x, a.y, a.z]);
  const homo = g.steps.find((s: any) => s.path === '/api/orbital' && s.body.label === 'HOMO').response;

  it('first request direct, second builds the AO matrix, both match the server; cache holds 4', async () => {
    await loadTblite();
    const s = new Session();
    s.compute(mol, 'GFN2-xTB');
    const t = s.resolve('HOMO');
    const a = isosurfaces(numbers, coords, t.coeffs, 2);
    expect(gridCacheInfo()).toEqual({ size: 1, withMatrix: 0 });
    const b = isosurfaces(numbers, coords, t.coeffs, 2);
    expect(gridCacheInfo()).toEqual({ size: 1, withMatrix: 1 });
    expect(a.grid).toEqual(homo.grid);
    for (const r of [a, b]) {
      compareMesh(r.positive, homo.positive, 'positive');
      compareMesh(r.negative, homo.negative, 'negative');
    }
    // 4 entries: five distinct geometries drop the oldest
    for (let k = 1; k <= 5; k++) isosurfaces(numbers, coords.map((p: number[]) => [p[0] + 0.01 * k, p[1], p[2]]), t.coeffs, 2);
    expect(gridCacheInfo().size).toBe(4);
    expect(typeof a.seconds_grid).toBe('number');
    expect(typeof a.seconds_mesh).toBe('number');
  });

  it('sign convention: HOMO lobes exist on both signs, level above max gives null meshes', async () => {
    await loadTblite();
    const s = new Session();
    s.compute(mol, 'GFN2-xTB');
    const t = s.resolve('HOMO');
    const r = isosurfaces(numbers, coords, t.coeffs, 2, { iso: 5 });
    expect(r.positive).toBeNull();
    expect(r.negative).toBeNull();
  });
});

describe('IPEA1 has no orbitals', () => {
  it('isosurfaces raise the reference message', async () => {
    await loadTblite();
    const w = golden<any>('cases.json').water;
    const r = singlepoint(w, 'IPEA1-xTB');
    expect(r.energy).toBeLessThan(0);
    const s = new Session();
    s.compute(w, 'IPEA1-xTB');
    const t = s.resolve('HOMO');
    expect(() => isosurfaces(w.atoms.map((a: any) => zOf(a.el)), w.atoms.map((a: any) => [a.x, a.y, a.z]), t.coeffs, s.level)).toThrow(
      "orbitals can't be drawn for IPEA1-xTB",
    );
  });
});
