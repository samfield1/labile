// Compute: the two steps that matter, in order.
//   Minimize: MMFF94 with every partial bond held at its calibrated TS length. Geometry only.
//   GFN TS:   the ts20 benchmark protocol. GFN1-xTB relax with partial bonds held, then a
//             GFN2-xTB single point for the energy (GFN1 builds, GFN2 scores).
// After GFN TS a GFN2 single point on the same structure fills the orbital panel. Then the
// major/minor box turns two GFN TS energies into a selectivity. Every energy carries its method.
import { h, row, btn, fmtE } from './util.js';

const HARTREE_KCAL = 627.509474;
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
  const slots = { major: null, minor: null };
  let lastTS = null; // last GFN TS result; stale after any geometry or topology change
  const abBox = h('div', { class: 'ab' });
  core.on('change', (d) => { if (lastTS && !core.streaming && (d?.geometry || d?.topology)) { lastTS.stale = true; renderAB(); } });

  async function ffMinimize() {
    const res = await run('ffmin', 'Minimize');
    if (res) { core.energy = null; showEnergy(); ui.setEnergy('Minimize done: geometry only. GFN TS gives the energy.'); }
  }
  async function gfnTS() {
    const res = await run('gfnts', 'GFN TS');
    if (!res) return;
    await singlepoint({ quiet: true }); // orbitals of the scored structure (same GFN2 energy)
    core.energy = { ...core.energy, hartree: res.energy_hartree, method: res.method, stale: false };
    const ex = ctx.lastExample;
    lastTS = { hartree: res.energy_hartree, method: res.method, stale: false, formula: formula(), solvent: solvent.value || null,
      name: core.mol.title || ex?.molecule?.title || 'structure', pair: ex?.pair || null };
    showEnergy(`<br>${res.note}`);
    renderAB();
  }
  function formula() {
    const c = {};
    for (const a of core.mol.atoms) c[a.el] = (c[a.el] || 0) + 1;
    return Object.keys(c).sort().map((e) => e + c[e]).join(' ');
  }
  function store(which) {
    if (!lastTS || lastTS.stale) return ui.status('run GFN TS on this structure first', 'warn');
    slots[which] = { ...lastTS };
    renderAB();
  }
  function renderAB() {
    const line = (which) => {
      const s = slots[which];
      return h('div', { class: 'ab-row' }, h('span', { class: 'ab-k' }, which), s ? `${s.name}  ${s.hartree.toFixed(6)} Eh` : '—');
    };
    const rows = [
      row(btn('Store as major', () => store('major'), 'keep the last GFN TS energy as the major (favoured) TS'),
        btn('Store as minor', () => store('minor'), 'keep the last GFN TS energy as the minor TS'),
        btn('Clear', () => { slots.major = slots.minor = null; renderAB(); })),
      line('major'), line('minor'),
    ];
    const { major, minor } = slots;
    if (major && minor) {
      if (major.formula !== minor.formula || major.solvent !== minor.solvent) {
        rows.push(h('div', { class: 'warn' }, major.formula !== minor.formula ? 'different molecular formulas: energies are not comparable' : 'different solvent models: energies are not comparable'));
      } else {
        const dE = (minor.hartree - major.hartree) * HARTREE_KCAL;
        rows.push(h('div', { class: 'ab-de ' + (dE > 0 ? 'ok' : 'bad') },
          `ΔE (minor − major) = ${dE >= 0 ? '+' : ''}${dE.toFixed(1)} kcal/mol`,
          h('span', { class: 'ab-note' }, dE > 0 ? '  major favoured ✓' : '  minor favoured ✗')));
        const p = major.pair && minor.pair && major.pair.n === minor.pair.n ? major.pair : null;
        if (p) rows.push(h('div', { class: 'ab-ref' }, `published: ${p.ddG === null ? 'sign only' : `DFT ΔΔG‡ ${p.ddG} kcal/mol`} · observed ${p.expt}`));
        rows.push(h('div', { class: 'muted' }, `${major.method}, ${major.solvent ? `ALPB ${major.solvent}` : 'gas phase'}, electronic energy`));
      }
    }
    if (lastTS) rows.push(h('div', { class: 'muted' }, `last GFN TS: ${lastTS.name}${lastTS.stale ? ' (stale: structure changed)' : ''}`));
    abBox.replaceChildren(...rows);
  }
  renderAB();

  body.append(
    row(
      btn('1 · Minimize', ffMinimize, 'Force-field clean-up (MMFF94). Partial bonds are held at their calibrated TS lengths, so a TS drawing keeps its TS shape. Instant; geometry only. Key: M'),
      btn('2 · GFN TS', gfnTS, 'GFN1-xTB relax with every partial bond held at its calibrated TS length, then a GFN2-xTB single point for the energy. A few seconds. Key: T'),
      solvent,
    ),
    out,
    h('div', { class: 'ab-title' }, 'Selectivity: major vs minor'),
    abBox,
    logEl,
  );
  ui.on('key', (e) => {
    if (e.key === 'm') ffMinimize();
    if (e.key === 't') gfnTS();
  });
  showEnergy();
}
