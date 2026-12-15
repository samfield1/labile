// Smoke test: load the app, run GFN TS on the endo TS example, then the orbital workflow (single
// point, HOMO surface, IBO list, bond orbitals, drag an atom and re-request HOMO with tracking),
// and check the console. Console errors fail the run except the RDKit-dependent "not ported yet"
// ones (the RDKit layer is a separate module); those are listed.
// Run against `npm run preview` (port 8790) or `npm run dev`; LABILE_URL overrides the address.
import { createRequire } from 'node:module';
const require = createRequire('/home/smansfield/.npm/_npx/5e2e484947874241/node_modules/');
const { chromium } = require('playwright');

const URL = process.env.LABILE_URL || 'http://localhost:8790/labile/';
const SHOT = process.env.LABILE_SHOT || '/tmp/claude-1000/s/070845016952/scratchpad/e2e-w9.png';
const errors = [];
const expected = []; // endpoints not ported yet in the stub handlers
const note = (s) => (/not ported yet/.test(s) ? expected : errors).push(s);

const browser = await chromium.launch({ args: ['--use-gl=swiftshader', '--enable-unsafe-swiftshader'] });
const pg = await browser.newPage({ viewport: { width: 1600, height: 950 } });
pg.on('console', (m) => { if (m.type() === 'error') note(`console.error: ${m.text()}`); });
pg.on('pageerror', (e) => note(`pageerror: ${e.message}`));
pg.on('requestfailed', (r) => note(`requestfailed: ${r.url()}`));
pg.on('response', (r) => { if (r.status() >= 400) note(`http ${r.status()}: ${r.url()}`); });

let failed = false;
try {
  await pg.goto(URL);
  // the app boots empty (examples load only when picked): wait for window.labile, then open one
  await pg.waitForFunction('window.labile && window.labile.loadExample && window.labile.session', null, { timeout: 30000 });
  await pg.evaluate(() => window.labile.loadExample('diels_alder.json'));
  await pg.waitForFunction('window.labile.core.mol.atoms.length > 0', null, { timeout: 30000 });
  // run on the endo TS entry (partial bonds, so the restrained relax is exercised)
  await pg.evaluate(() => { const L = window.labile; return L.restoreSnapshot?.(1); });
  console.log('atoms', await pg.evaluate('window.labile.core.mol.atoms.length'),
    'bonds<1', await pg.evaluate('window.labile.core.mol.bonds.filter(b => b.order > 0 && b.order < 0.99).length'));
  const res = await pg.evaluate(async () => {
    const r = await window.labile.run('gfnts', 'GFN TS');
    return r && { energy_hartree: r.energy_hartree, method: r.method, converged: r.converged, steps: r.steps, seconds: r.seconds, n_partial: r.n_partial };
  });
  if (!res || typeof res.energy_hartree !== 'number') throw new Error('GFN TS returned no energy');
  console.log('GFN TS', JSON.stringify(res));
  if (res.converged === false) { failed = true; console.log('GFN TS not converged'); }

  // ---- orbital workflow (the Web Worker serving what server.py + live.py served) ----------------
  const check = (ok, msg) => { if (!ok) { failed = true; console.log('FAIL:', msg); } };
  const surfaces = () => pg.evaluate('window.labile.viewer.surfaceGroup.children.length');

  // 1. single point (the orbital panel's "Compute orbitals" action)
  const t0 = Date.now();
  const sp = await pg.evaluate(async () => {
    const r = await window.labile.singlepoint();
    return r && { method: r.method, e: r.energy_hartree, homo: r.homo, gap: r.gap_ev, orbitals: r.orbitals.length, wbo: r.wbo.length, secs: r.seconds };
  });
  console.log('single point', JSON.stringify(sp), `${Date.now() - t0} ms round trip`);
  check(sp && sp.method === 'GFN2-xTB' && sp.orbitals > 0 && sp.e < 0, 'single point response');

  // 2. HOMO from the orbital panel: click the button, wait for a mesh in the viewer
  check((await surfaces()) === 0, 'no surfaces before HOMO');
  const t1 = Date.now();
  await pg.evaluate(() => [...document.querySelectorAll('button')].find((b) => b.textContent.trim() === 'HOMO').click());
  await pg.waitForFunction('window.labile.viewer.surfaceGroup.children.length > 0', null, { timeout: 60000 });
  console.log('HOMO surface meshes', await surfaces(), `${Date.now() - t1} ms`);
  const info = await pg.evaluate(() => document.body.innerText.match(/overlap with previous frame [0-9.]+/)?.[0]);
  console.log('panel:', info);
  check(!!info, 'orbital panel reports the overlap line');

  // 3. IBOs: Bond orbitals -> List all IBOs
  await pg.evaluate(() => [...document.querySelectorAll('button')].find((b) => b.textContent.trim() === 'Bond orbitals').click());
  await pg.evaluate(() => [...document.querySelectorAll('button')].find((b) => b.textContent.trim() === 'List all IBOs').click());
  await pg.waitForFunction("document.querySelectorAll('tr[data-label^=\"IBO:\"]').length > 0", null, { timeout: 60000 });
  const nIbo = await pg.evaluate("document.querySelectorAll('tr[data-label^=\"IBO:\"]').length");
  console.log('IBO rows', nIbo);
  check(nIbo > 5, 'IBO list');

  // 4. select a C-C bond, the list follows the selection: sigma/pi and their antibonds
  const bond = await pg.evaluate(() => {
    const { core } = window.labile;
    const b = core.mol.bonds.find((x) => x.order >= 0.99 && core.mol.atoms[x.i].el === 'C' && core.mol.atoms[x.j].el === 'C');
    core.select([b.i, b.j]);
    return [b.i, b.j];
  });
  await pg.waitForFunction("document.querySelectorAll('tr[data-label^=\"ANTI:\"]').length > 0", null, { timeout: 60000 });
  const bo = await pg.evaluate(async (atoms) => {
    const { core, post } = window.labile;
    const d = await post('/api/bond_orbitals', { molecule: core.toJSON(), atoms, method: core.method, solvent: core.solvent });
    return d.orbitals.map((o) => `${o.label} ${o.name}`);
  }, bond);
  console.log('bond', bond, 'orbitals', bo.join(' | '));
  check(bo.some((x) => x.includes('σ(')) && bo.some((x) => x.includes('*(')), 'bond orbitals contain sigma and an antibond');

  // 5. drag one atom a little, re-request HOMO: tracking reports an overlap with the previous frame
  const moved = await pg.evaluate(async () => {
    const { core, post } = window.labile;
    const c = core.mol.atoms.map((a) => [a.x, a.y, a.z]);
    c[0][0] += 0.04;
    core.setCoords(c, { emit: false });
    const d = await post('/api/orbital', { molecule: core.toJSON(), method: core.method, solvent: core.solvent, label: 'HOMO', iso: 0.05, spacing: 0.3, recompute: true, max_points: 72 });
    return { overlap: d.overlap, index: d.index, now_called: d.now_called, positive: d.positive && d.positive.vertices.constructor.name, nverts: d.positive && d.positive.vertices.length / 3 };
  });
  console.log('after moving an atom', JSON.stringify(moved));
  check(moved.overlap > 0.5 && moved.overlap < 1 && moved.now_called === 'HOMO', 'tracking overlap after a small move');
  check(moved.positive === 'Float32Array' || moved.positive === 'Array', 'mesh arrives as typed arrays');
} catch (e) {
  failed = true;
  console.log('FAIL:', e.message);
}
await pg.screenshot({ path: SHOT });
await browser.close();
if (expected.length) console.log(`expected (not ported yet), ${expected.length}:\n  ` + [...new Set(expected)].join('\n  '));
if (errors.length) console.log(`UNEXPECTED errors:\n  ` + errors.join('\n  '));
process.exit(failed || errors.length ? 1 : 0);
