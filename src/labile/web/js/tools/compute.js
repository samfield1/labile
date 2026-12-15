// Compute: the two steps that matter, in order.
//   Minimize: MMFF94 with every partial bond held at its calibrated TS length. Geometry only.
//   GFN TS:   the ts20 benchmark protocol. GFN1-xTB relax with partial bonds held, then a
//             GFN2-xTB single point for the energy (GFN1 builds, GFN2 scores).
// After GFN TS a GFN2 single point on the same structure fills the orbital panel. Snapshots
// (snapshots.js) compare energies between structures. Every energy carries its method.
import { h, fmtE } from './util.js';
import { engine, setEngine } from '../api.js';

const SCORE_METHOD = 'GFN2-xTB';
const SOLVENTS = ['water', 'acetonitrile', 'methanol', 'dmso', 'thf', 'toluene', 'dichloromethane', 'chloroform', 'benzene', 'acetone', 'dmf'];

export function mount(ctx, body) {
  const { core, job, post, ui } = ctx;
  core.method = SCORE_METHOD;
  // solvent: one setting for GFN TS, the orbitals and the saved DFT inputs; remembered
  const solvent = h('select', { title: 'Implicit solvent for GFN TS and the orbitals (ALPB), and for saved inputs (CPCM / SMD). Compare energies only within one solvent.' },
    h('option', { value: '' }, 'Gas phase'), ...SOLVENTS.map((s) => h('option', { value: s }, s)));
  const setSolvent = (v) => { core.solvent = v || null; solvent.value = v || ''; localStorage.setItem('labile.solvent', v || ''); invalidate(); };
  solvent.onchange = () => setSolvent(solvent.value);
  core.solvent = localStorage.getItem('labile.solvent') || null;
  solvent.value = core.solvent || '';
  const out = h('div', { class: 'energy-out' });
  const logEl = h('div', { class: 'log' });
  ui.on('log', (m) => { logEl.textContent += m + '\n'; logEl.scrollTop = 1e9; });
  let busy = false;

  const params = () => ({ molecule: core.toJSON(), method: SCORE_METHOD, solvent: core.solvent, restraints: [] });

  function invalidate() { if (core.energy) core.energy.stale = true; showEnergy(); }
  function showEnergy(extra = '') {
    const e = core.energy;
    ui.setEnergy(e ? `${e.stale ? 'stale · ' : ''}E ${e.hartree.toFixed(6)} Eh · ${e.method}${core.solvent ? ` · ALPB ${core.solvent}` : ''}` : 'no energy');
    out.innerHTML = e ? `<div class="num">E ${fmtE(e.hartree)} Eh ${e.stale ? '<span class="warn">stale: the structure changed</span>' : ''}</div><div class="muted">${e.method}${core.solvent ? `, ALPB ${core.solvent}` : ', gas phase'}${e.gap ? ` · HOMO–LUMO gap ${e.gap.toFixed(3)} eV` : ''}</div>${extra ? `<div class="faint">${extra}</div>` : ''}` : '<div class="faint">No energy yet. GFN TS gives one.</div>';
  }

  // GFN2 single point at the current geometry: energy, charges, orbitals. Used by the orbital panel.
  async function singlepoint({ quiet = false } = {}) {
    try {
      const r = await post('/api/singlepoint', params());
      core.energy = { hartree: r.energy_hartree, method: r.method, gap: r.gap_ev, stale: false };
      ctx.viewer.charges = r.charges;
      ctx.lastSP = r;
      showEnergy();
      ui.emit('sp', r);
      ctx.viewer.rebuild();
      if (!quiet) ui.status(`orbitals: ${r.method} single point, ${(r.seconds * 1000).toFixed(0)} ms`);
      return r;
    } catch (e) { ui.error(e); }
  }
  ctx.singlepoint = singlepoint;

  async function run(op, label) {
    if (busy) return ui.status('busy', 'warn');
    busy = true;
    ui.busy(true, `${label}…`);
    core.checkpoint(label);
    core.streaming = true;
    const t0 = performance.now();
    try {
      const res = await job(op, { ...params(), params: {} }, (d) => {
        if (d.type === 'frame') {
          core.setCoords(d.coords);
          ui.setEnergy(`${label} step ${d.step}: E ${d.energy_hartree.toFixed(6)} Eh  fmax ${d.fmax.toFixed(3)} eV/Å  [${d.method}]`);
        }
      });
      if (res.molecule) core.setMolecule(res.molecule, { keepUndo: false });
      const secs = ((performance.now() - t0) / 1000).toFixed(2);
      ui.log(`${label}: ${res.converged === false ? 'NOT converged' : 'done'} in ${secs}s${res.note ? '\n  ' + res.note : ''}`);
      ui.status(`${label} finished (${secs}s) [${res.method}]`);
      return res;
    } catch (e) { ui.error(e); } finally {
      core.streaming = false;
      busy = false;
      ui.busy(false);
    }
  }
  ctx.run = run;
  core.on('change', (d) => {
    if (d?.topology) ctx.viewer.charges = null; // charges index atoms: adding or deleting one makes them meaningless
    if (d?.meta || d?.geometry || d?.topology) invalidate();
  });

  // ---- the two steps ------------------------------------------------------------------------
  async function ffMinimize() {
    const res = await run('ffmin', 'Minimize');
    if (res) { core.energy = null; showEnergy(); ui.setEnergy('Minimize: geometry only (GFN TS gives an energy)'); }
  }
  async function gfnTS() {
    const res = await run('gfnts', 'GFN TS');
    if (!res) return;
    await singlepoint({ quiet: true }); // orbitals of the scored structure (same GFN2 energy)
    core.energy = { ...core.energy, hartree: res.energy_hartree, method: res.method, stale: false };
    showEnergy(res.note || '');
  }
  Object.assign(ctx.actions, {
    minimize: { label: 'Minimize', key: 'M', run: ffMinimize, enabled: () => core.mol.atoms.length > 0 },
    gfnts: { label: 'GFN TS', key: 'T', run: gfnTS, enabled: () => core.mol.atoms.length > 0 },
    orbitals: { label: 'Compute orbitals', run: () => singlepoint(), enabled: () => core.mol.atoms.length > 0 },
  });
  ctx.engineItems = () => [
    { label: 'Browser (tblite WebAssembly)', checked: () => engine() === 'wasm', run: () => { setEngine('wasm'); ui.status('GFN TS runs in the browser'); } },
    { label: 'Server (native tblite)', checked: () => engine() === 'server', run: () => { setEngine('server'); ui.status('GFN TS runs on the server'); } },
    { note: 'Browser engine covers GFN TS; orbitals and Minimize still use the server.' },
  ];
  ctx.solventItems = () => [{ label: 'Gas phase', checked: () => !core.solvent, run: () => setSolvent('') }, { sep: true },
    ...SOLVENTS.map((v) => ({ label: v, checked: () => core.solvent === v, run: () => setSolvent(v) }))];
  // toolbar: the two steps, in order, and the solvent they run in
  const bar = document.getElementById('computebar');
  bar?.append(
    h('button', { class: 'primary', onclick: ffMinimize, title: 'Force-field clean-up (MMFF94). Partial bonds are held at their calibrated TS lengths, so a TS sketch keeps its shape. Instant; geometry only.' }, 'Minimize', h('span', { class: 'kbd' }, 'M')),
    h('button', { class: 'primary', onclick: gfnTS, title: 'GFN1-xTB relax with every partial bond held at its calibrated TS length, then a GFN2-xTB single point for the energy. A few seconds.' }, 'GFN TS', h('span', { class: 'kbd' }, 'T')),
    solvent,
  );
  const logHead = h('div', { class: 'sub hidden' }, 'Log');
  ui.on('log', () => logHead.classList.remove('hidden'));
  body.append(out, logHead, logEl);
  showEnergy();
}
