// Compute: GFN1-xTB (default) in-process (tblite). Single point, relax, Quick clean (partial bonds ->
// Pauling targets -> restrained relax), Auto-TS (assemble, clean, scan, Sella, freq), Sella,
// and xtb GFN-FF through the binary. Optimiser frames stream back and animate the structure.
// Every energy shown carries its method.
import { h, row, btn, debounce, fmtE, PAULING } from './util.js';

export function mount(ctx, body) {
  const { core, post, job, ui } = ctx;
  const method = h('select', { title: 'Level of theory for every number in this panel. GFN1-xTB is the default: in our 28-TS benchmark it held 17 DFT saddles vs 9 for GFN2. Both are semi-empirical tight binding, fine for geometries and qualitative orbitals, not parameterised for TS energies.' }, ...['GFN1-xTB', 'GFN2-xTB', 'IPEA1-xTB'].map((m) => h('option', { value: m }, m)));
  const solvent = h('select', { title: 'Implicit solvent (ALPB continuum model) for every calculation here' }, h('option', { value: '' }, 'gas phase'),
    ...['water', 'acetonitrile', 'methanol', 'dmso', 'thf', 'toluene', 'dichloromethane', 'chloroform', 'benzene', 'acetone', 'dmf'].map((s) => h('option', { value: s }, `ALPB ${s}`)));
  method.onchange = () => { core.method = method.value; invalidate(); };
  solvent.onchange = () => { core.solvent = solvent.value || null; invalidate(); };
  const live = h('input', { type: 'checkbox' });
  const k = h('input', { type: 'number', step: 1, value: 10, title: 'How hard Quick clean holds each partial bond at its target length (eV/Å²). Higher = stiffer.' });
  const out = h('div', { class: 'mono' });
  const logEl = h('div', { class: 'log' });
  ui.on('log', (m) => { logEl.textContent += m + '\n'; logEl.scrollTop = 1e9; });
  let busy = false;

  function invalidate() { if (core.energy) core.energy.stale = true; showEnergy(); }
  function showEnergy(extra = '') {
    const e = core.energy;
    ui.setEnergy(e ? `${e.stale ? '~' : ''}E = ${e.hartree.toFixed(6)} Eh  [${e.method}]${e.gap ? `  gap ${e.gap.toFixed(2)} eV` : ''}` : '—');
    out.innerHTML = e ? `E ${fmtE(e.hartree)} Eh ${e.stale ? '<span class="warn">(stale: geometry changed)</span>' : ''}<br>method ${e.method}${e.gap ? `<br>HOMO–LUMO gap ${e.gap.toFixed(3)} eV` : ''}${e.gnorm !== undefined ? `<br>|grad| ${e.gnorm.toFixed(4)} Eh/a0` : ''}${extra}` : '';
  }
  const params = () => ({ molecule: core.toJSON(), method: method.value, solvent: solvent.value || null, restraints: core.restraints });

  async function singlepoint({ quiet = false } = {}) {
    try {
      const r = await post('/api/singlepoint', params());
      core.energy = { hartree: r.energy_hartree, method: r.method, gap: r.gap_ev, gnorm: r.gradient_norm, stale: false };
      core.wbo = new Map(r.wbo.map((b) => [`${b.i}-${b.j}`, b.order]));
      ctx.viewer.charges = r.charges;
      ctx.lastSP = r;
      showEnergy(`<br>${r.seconds * 1000 | 0} ms`);
      ui.emit('sp', r);
      ui.emit('wbo');
      ctx.viewer.rebuild();
      if (!quiet) ui.status(`single point ${r.method}: ${r.energy_hartree.toFixed(6)} Eh, ${(r.seconds * 1000).toFixed(0)} ms`);
      return r;
    } catch (e) { ui.error(e); }
  }
  ctx.singlepoint = singlepoint;

  async function run(op, extra = {}, label = op, { sp = true } = {}) {
    if (busy) return ui.status('busy', 'warn');
    busy = true;
    ui.busy(true, `${label}…`);
    core.checkpoint(label);
    core.streaming = true;
    const t0 = performance.now();
    let n = 0;
    try {
      const res = await job(op, { ...params(), params: extra }, (d) => {
        if (d.type === 'frame') {
          n++;
          core.setCoords(d.coords);
          ui.setEnergy(`${label} step ${d.step}: E ${d.energy_hartree.toFixed(6)} Eh  fmax ${d.fmax.toFixed(3)} eV/Å  [${d.method}]`);
        } else if (d.type === 'scanpoint') ui.emit('scanpoint', d);
      });
      if (res.molecule) {
        const keepRestraints = core.restraints;
        core.setMolecule(res.molecule, { keepUndo: false });
        core.restraints = keepRestraints;
      }
      if (res.energy_hartree !== undefined) {
        core.energy = { hartree: res.energy_hartree, method: res.method, stale: false };
      }
      const secs = ((performance.now() - t0) / 1000).toFixed(2);
      ui.log(`${label}: ${res.converged === false ? 'NOT converged' : 'done'} in ${secs}s, ${res.calls ?? '?'} gradient calls${res.note ? '\n  ' + res.note : ''}`);
      if (res.frequencies) { ui.emit('freq', res.frequencies); ui.log(`  frequencies: ${res.frequencies.n_imaginary} imaginary; lowest ${res.frequencies.wavenumbers.slice(0, 3).map((x) => x.toFixed(0)).join(', ')} cm-1`); }
      if (res.profile) ui.emit('profile', res.profile);
      if (res.frames && res.ts_index !== undefined) core.setCoords(res.frames[res.ts_index]);
      ui.status(`${label} finished (${secs}s) [${res.method || method.value}]`);
      if (sp) await singlepoint({ quiet: true });
      return res;
    } catch (e) { ui.error(e); } finally {
      core.streaming = false;
      busy = false;
      ui.busy(false);
    }
  }
  ctx.run = run;

  const liveSP = debounce(() => { if (live.checked && !core.streaming && core.mol.atoms.length) singlepoint({ quiet: true }); }, 120);
  core.on('change', (d) => { if (d?.meta || d?.geometry || d?.topology) invalidate(); if (!core.streaming) liveSP(); });

  // ---- demo: two buttons and the major/minor comparison ----------------------------------
  const HARTREE_KCAL = 627.509474;
  const slots = { major: null, minor: null };
  let lastTS = null;  // last GFN TS result, invalidated by any geometry or topology change
  const abBox = h('div', { class: 'ab' });
  core.on('change', (d) => { if (lastTS && (d?.geometry || d?.topology)) { lastTS.stale = true; renderAB(); } });

  async function ffMinimize() {
    const res = await run('ffmin', {}, 'Minimize', { sp: false });
    if (res) { core.energy = null; showEnergy(); ui.setEnergy('Minimize done: geometry only. Press GFN TS for an energy.'); }
  }
  async function gfnTS() {
    const res = await run('gfnts', {}, 'GFN TS', { sp: false });
    if (!res) return;
    const ex = ctx.lastExample;
    lastTS = { hartree: res.energy_hartree, method: res.method, stale: false, n: core.mol.atoms.length,
      formula: formula(), name: core.mol.title || ex?.molecule?.title || 'structure', pair: ex?.pair || null };
    showEnergy(`<br>${res.note}`);
    renderAB();
  }
  function formula() {
    const c = {};
    for (const a of core.mol.atoms) c[a.el] = (c[a.el] || 0) + 1;
    return Object.keys(c).sort().map((e) => e + c[e]).join(' ');
  }
  function store(which) {
    if (!lastTS || lastTS.stale) return ui.status('press GFN TS on this structure first', 'warn');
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
      if (major.formula !== minor.formula) {
        rows.push(h('div', { class: 'warn' }, 'different molecular formulas: energies are not comparable'));
      } else {
        const dE = (minor.hartree - major.hartree) * HARTREE_KCAL;
        rows.push(h('div', { class: 'ab-de ' + (dE > 0 ? 'ok' : 'bad') },
          `ΔE (minor − major) = ${dE >= 0 ? '+' : ''}${dE.toFixed(1)} kcal/mol`,
          h('span', { class: 'ab-note' }, dE > 0 ? '  major favoured ✓' : '  minor favoured ✗')));
        const p = major.pair && minor.pair && major.pair.n === minor.pair.n ? major.pair : null;
        if (p) rows.push(h('div', { class: 'ab-ref' }, `published: ${p.ddG === null ? 'sign only' : `DFT ΔΔG‡ ${p.ddG} kcal/mol`} · observed ${p.expt}`));
        rows.push(h('div', { class: 'muted' }, `${major.method}, gas phase, electronic energy`));
      }
    }
    if (lastTS) rows.push(h('div', { class: 'muted' }, `last GFN TS: ${lastTS.name}${lastTS.stale ? ' (stale: structure changed)' : ''}`));
    abBox.replaceChildren(...rows);
  }
  renderAB();

  body.append(
    row(
      btn('Minimize', ffMinimize, 'Force-field clean-up of the structure on screen (MMFF94). Partial bonds are held at their calibrated TS lengths, so a TS drawing keeps its TS shape. Instant; geometry only. Key: M'),
      btn('GFN TS', gfnTS, 'The benchmark protocol: GFN1-xTB relax with every partial bond held at its calibrated TS length, then a GFN2-xTB single point for the energy. A few seconds. Key: T'),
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
