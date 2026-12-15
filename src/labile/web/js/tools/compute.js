// Compute: the two steps that matter, in order.
//   Minimize: MMFF94 with every partial bond held at its calibrated TS length. Geometry only.
//   GFN TS:   the ts20 benchmark protocol. GFN1-xTB relax with partial bonds held, then a
//             GFN2-xTB single point for the energy (GFN1 builds, GFN2 scores).
// After GFN TS a GFN2 single point on the same structure fills the orbital panel. Snapshots
// (snapshots.js) compare energies between structures. Every energy carries its method.
import { h, row, btn, fmtE } from './util.js';

const SCORE_METHOD = 'GFN2-xTB';

export function mount(ctx, body) {
  const { core, job, post, ui } = ctx;
  core.method = SCORE_METHOD;
  const solvent = h('select', { title: 'Implicit solvent (ALPB) for GFN TS and the orbitals. Major and minor must use the same one.' },
    h('option', { value: '' }, 'gas phase'),
    ...['water', 'acetonitrile', 'methanol', 'dmso', 'thf', 'toluene', 'dichloromethane', 'chloroform', 'benzene', 'acetone', 'dmf'].map((s) => h('option', { value: s }, `ALPB ${s}`)));
  solvent.onchange = () => { core.solvent = solvent.value || null; invalidate(); };
  const out = h('div', { class: 'mono' });
  const logEl = h('div', { class: 'log' });
  ui.on('log', (m) => { logEl.textContent += m + '\n'; logEl.scrollTop = 1e9; });
  let busy = false;

  const params = () => ({ molecule: core.toJSON(), method: SCORE_METHOD, solvent: solvent.value || null, restraints: [] });

  function invalidate() { if (core.energy) core.energy.stale = true; showEnergy(); }
  function showEnergy(extra = '') {
    const e = core.energy;
    ui.setEnergy(e ? `${e.stale ? '~' : ''}E = ${e.hartree.toFixed(6)} Eh  [${e.method}]` : '—');
    out.innerHTML = e ? `E ${fmtE(e.hartree)} Eh ${e.stale ? '<span class="warn">(stale: structure changed)</span>' : ''}<br>${e.method}${e.gap ? `<br>HOMO–LUMO gap ${e.gap.toFixed(3)} eV` : ''}${extra}` : '';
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
  core.on('change', (d) => { if (d?.meta || d?.geometry || d?.topology) invalidate(); });

  // ---- the two steps ------------------------------------------------------------------------
  async function ffMinimize() {
    const res = await run('ffmin', 'Minimize');
    if (res) { core.energy = null; showEnergy(); ui.setEnergy('Minimize done: geometry only. GFN TS gives the energy.'); }
  }
  async function gfnTS() {
    const res = await run('gfnts', 'GFN TS');
    if (!res) return;
    await singlepoint({ quiet: true }); // orbitals of the scored structure (same GFN2 energy)
    core.energy = { ...core.energy, hartree: res.energy_hartree, method: res.method, stale: false };
    showEnergy(`<br>${res.note}`);
  }
  body.append(
    row(
      btn('1 · Minimize', ffMinimize, 'Force-field clean-up (MMFF94). Partial bonds are held at their calibrated TS lengths, so a TS drawing keeps its TS shape. Instant; geometry only. Key: M'),
      btn('2 · GFN TS', gfnTS, 'GFN1-xTB relax with every partial bond held at its calibrated TS length, then a GFN2-xTB single point for the energy. A few seconds. Key: T'),
      solvent,
    ),
    out,
    logEl,
  );
  ui.on('key', (e) => {
    if (e.key === 'm') ffMinimize();
    if (e.key === 't') gfnTS();
  });
  showEnergy();
}
