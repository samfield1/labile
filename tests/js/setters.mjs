// Unit checks for the GaussView-style per-end coordinate setters in web/js/core.js.
// core.js has no imports, so load it from a data: URL (the web tree is not an npm package).
import { readFileSync } from 'node:fs';
import { fileURLToPath } from 'node:url';
import assert from 'node:assert/strict';

const src = readFileSync(fileURLToPath(new URL('../../src/lobile/web/js/core.js', import.meta.url)), 'utf8');
const { EditorCore, distance, angle, dihedral } = await import('data:text/javascript;base64,' + Buffer.from(src).toString('base64'));

// zig-zag hexane carbon chain 0-1-2-3-4-5
function chain() {
  const c = new EditorCore();
  const atoms = [];
  for (let k = 0; k < 6; k++) atoms.push({ el: 'C', x: 1.27 * k, y: k % 2 ? 0.85 : 0, z: k > 3 ? 0.4 * (k - 3) : 0 });
  const bonds = [];
  for (let k = 0; k < 5; k++) bonds.push({ i: k, j: k + 1, order: 1 });
  c.setMolecule({ atoms, bonds, charge: 0, mult: 1 }, { keepUndo: false });
  return c;
}
const P = (c) => c.mol.atoms.map((a) => [a.x, a.y, a.z]);
const moved = (before, c) => P(c).map((p, i) => Math.hypot(p[0] - before[i][0], p[1] - before[i][1], p[2] - before[i][2]) > 1e-9);
const near = (a, b, tol, msg) => assert.ok(Math.abs(a - b) < tol, `${msg}: ${a} vs ${b}`);
const ids = (mask) => mask.flatMap((m, i) => (m ? [i] : []));

// distance: only atom 3 moves
let c = chain(); let b0 = P(c);
c.setDistance(2, 3, 2.0, { a: 'fixed', b: 'atom' });
near(distance(c.pos(2), c.pos(3)), 2.0, 1e-9, 'distance atom');
assert.deepEqual(ids(moved(b0, c)), [3]);

// distance: both groups move, half each
c = chain(); b0 = P(c);
c.setDistance(2, 3, 2.0, { a: 'group', b: 'group' });
near(distance(c.pos(2), c.pos(3)), 2.0, 1e-9, 'distance both');
assert.deepEqual(ids(moved(b0, c)), [0, 1, 2, 3, 4, 5]);
near(distance(c.pos(0), c.pos(1)), distance(b0[0], b0[1]), 1e-9, 'group rigid');

// legacy string modes still work
c = chain(); c.setDistance(2, 3, 1.8, 'auto');
near(distance(c.pos(2), c.pos(3)), 1.8, 1e-9, 'legacy auto');

// angle: rotate only atom 3
c = chain(); b0 = P(c);
c.setAngle(1, 2, 3, 100, { a: 'fixed', b: 'rotatom' });
near(angle(c.pos(1), c.pos(2), c.pos(3)), 100, 1e-6, 'angle rotatom');
assert.deepEqual(ids(moved(b0, c)), [3]);

// angle: translate group keeps 3's substituents rigid and moves them by 3's displacement
c = chain(); b0 = P(c);
c.setAngle(1, 2, 3, 95, { a: 'fixed', b: 'transgroup' });
near(angle(c.pos(1), c.pos(2), c.pos(3)), 95, 1e-6, 'angle transgroup');
assert.deepEqual(ids(moved(b0, c)), [3, 4, 5]);
near(distance(c.pos(4), c.pos(5)), distance(b0[4], b0[5]), 1e-9, 'transgroup rigid');

// angle: both rotate groups
c = chain();
c.setAngle(1, 2, 3, 130, { a: 'rotgroup', b: 'rotgroup' });
near(angle(c.pos(1), c.pos(2), c.pos(3)), 130, 1e-6, 'angle both');

// dihedral: rotate the 3-side group only
c = chain(); b0 = P(c);
c.setDihedral(1, 2, 3, 4, 60, { a: 'fixed', b: 'rotgroup' });
near(dihedral(c.pos(1), c.pos(2), c.pos(3), c.pos(4)), 60, 1e-6, 'dihedral rotgroup');
assert.deepEqual(ids(moved(b0, c)), [4, 5]);

// dihedral: rotate only atom 1, both ends
c = chain(); b0 = P(c);
c.setDihedral(1, 2, 3, 4, -45, { a: 'rotatom', b: 'rotatom' });
near(dihedral(c.pos(1), c.pos(2), c.pos(3), c.pos(4)), -45, 1e-6, 'dihedral rotatom');
assert.deepEqual(ids(moved(b0, c)), [1, 4]);

// selection remove option
c = chain(); c.select([1, 2, 3]); c.select([2], { remove: true });
assert.deepEqual(c.selectionOrdered(), [1, 3]);

console.log('setters ok');
