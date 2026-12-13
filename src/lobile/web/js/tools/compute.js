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

  async function run(op, extra = {}, label = op) {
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
      await singlepoint({ quiet: true });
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

  body.append(
    row(method, solvent),
    row(btn('Single point', () => singlepoint(), 'Energy, charges, Wiberg orders and orbitals at the current geometry. Nothing moves. ~ms with GFN1-xTB. Key: E'), h('label', { title: 'Recompute the single point (energy, orbitals) after every edit' }, live, 'live')),
    row(
      btn('Relax', () => run('relax', {}, 'relax'), 'Minimise to the nearest energy minimum (reactant, product, intermediate). Partial bonds are NOT held, so a TS sketch will collapse. Pinned restraints are kept.'),
      btn('TS minimize', () => run('tsmin', { n_conformers: 30, polish: 3 }, 'TS minimize'), 'Drawing → TS-shaped structure: 30 embeddings with forming rings closed, partial-bond force field (calibrated half-bond lengths, attack angles), face check, GFN1 ranking, short GFN1 polish of the best 3 under half-bond restraints. A restrained minimum, not a saddle. ~15 s. Key: M'),
      btn('Quick clean', () => run('clean', { k: parseFloat(k.value) }, 'quick clean'), 'Tidy a TS sketch: each partial bond is held at the length its order implies (fitted Pauling relation) while everything else relaxes. Fast; does not find the saddle point. Key: Q'),
      btn('Auto TS', () => run('guidedts', {}, 'auto TS'), 'Find the transition state from your sketch: TS-shaped conformers → quick clean → scan along the partial bonds → saddle search → frequency check (want 1 imaginary). Includes Assemble, Quick clean and Sella. Key: T'),
      btn('Scan TS', () => run('autots', {}, 'scan TS'), 'Older TS route (assemble + clean + scan + Sella). Superseded by Auto TS; kept for comparison.'),
    ),
    row(
      btn('Sella TS', () => run('sella', {}, 'Sella'), 'Saddle-point search from the current geometry only. Use when you are already close to the TS (e.g. after Quick clean).'),
      btn('Frequencies', async () => { ui.busy(true, 'Hessian…'); try { const f = await post('/api/freq', params()); ui.emit('freq', f); ui.log(`freq: ${f.n_imaginary} imaginary; lowest ${f.wavenumbers.slice(0, 4).map((x) => x.toFixed(0)).join(', ')} cm-1 [${f.method}]`); } catch (e) { ui.error(e); } finally { ui.busy(false); } }, 'Vibrational frequencies from the Hessian. A true TS has exactly one imaginary mode; a minimum has none. Result goes to the log.'),
      btn('GFN-FF opt', () => run('xtb_opt', { gfn: 'ff' }, 'GFN-FF (xtb)'), 'Optimise with the GFN-FF force field (xtb program), partial bonds held as distance constraints. Cruder than GFN2 but force-field fast for big systems.'),
      btn('Assemble', async () => { try { const d = await post('/api/assemble', { molecule: core.toJSON() }); core.setMolecule(d.molecule, { label: 'assemble' }); ui.log('assemble: ' + d.log.join('; ')); } catch (e) { ui.error(e); } }, 'Place separate fragments joined by partial bonds face-to-face at their bonding distance, rigidly. No energy is computed. Auto TS already does this.'),
    ),
    row(h('label', { class: 'muted' }, 'partial-bond k', k)),
    out, logEl,
  );
  ui.on('key', (e) => {
    if (e.key === 'm') run('tsmin', { n_conformers: 30, polish: 3 }, 'TS minimize');
    if (e.key === 'q') run('clean', { k: parseFloat(k.value) }, 'quick clean');
    if (e.key === 't') run('guidedts', {}, 'auto TS');
    if (e.key === 'e') singlepoint();
    if (e.key === 'r') run('relax', {}, 'relax');
  });
  showEnergy();
}
