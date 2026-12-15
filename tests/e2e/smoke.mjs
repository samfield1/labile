// Smoke test: load the app, run GFN TS on the structure it boots with, check the console.
// Run against `npm run preview` (port 8790) or `npm run dev`; LABILE_URL overrides the address.
import { createRequire } from 'node:module';
const require = createRequire('/home/smansfield/.npm/_npx/5e2e484947874241/node_modules/');
const { chromium } = require('playwright');

const URL = process.env.LABILE_URL || 'http://localhost:8790/labile/';
const SHOT = process.env.LABILE_SHOT || '/tmp/claude-1000/s/070845016952/scratchpad/e2e-w3.png';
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
} catch (e) {
  failed = true;
  console.log('FAIL:', e.message);
}
await pg.screenshot({ path: SHOT });
await browser.close();
if (expected.length) console.log(`expected (not ported yet), ${expected.length}:\n  ` + [...new Set(expected)].join('\n  '));
if (errors.length) console.log(`UNEXPECTED errors:\n  ` + errors.join('\n  '));
process.exit(failed || errors.length ? 1 : 0);
