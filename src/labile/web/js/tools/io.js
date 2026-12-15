// Files: open (button or drag-drop onto the viewport), save inputs for ORCA / Gaussian / xyz
// (export.js), and the bundled examples
// (web/examples/*.json, built by examples/*/build.py) with their citation.
import { h, row, btn, download } from './util.js';
import { ELEMENTS } from '../core.js';
import { DEFAULTS, METHODS, isTS, orcaInput, gaussianInput, xyzBlock, safeName, zip } from '../export.js';

export function mount(ctx, body) {
  const { core, post, ui, viewer } = ctx;
  const file = h('input', { type: 'file', accept: '.xyz,.mol,.sdf,.mol2,.pdb,.cdxml,.smi', style: 'display:none' });
  const charge = h('input', { type: 'number', step: 1, value: 0, title: 'charge for formats that do not carry one (xyz)' });
  async function openText(name, text) {
    const fmt = name.split('.').pop().toLowerCase();
    try {
      const m = await post('/api/load', { text, fmt, charge: parseInt(charge.value, 10) || 0, title: name });
      core.setMolecule(m);
      viewer.fit();
      ui.status(`${name}: ${m.atoms.length} atoms, charge ${m.charge}`);
    } catch (e) { ui.error(e); }
  }
  file.onchange = async () => { const f = file.files[0]; if (f) openText(f.name, await f.text()); file.value = ''; };
  const vp = document.getElementById('viewport');
  vp.addEventListener('dragover', (e) => e.preventDefault());
  vp.addEventListener('drop', async (e) => { e.preventDefault(); const f = e.dataTransfer.files[0]; if (f) openText(f.name, await f.text()); });

  // ---- Save: input files for the DFT engines (export.js) ---------------------------------------
  const SKEY = 'labile.export.v1';
  const opts = { engine: 'orca', scope: 'current', orca: { ...DEFAULTS.orca }, gaussian: { ...DEFAULTS.gaussian } };
  try { const o = JSON.parse(localStorage.getItem(SKEY)); if (o) for (const k of Object.keys(opts)) if (o[k] !== undefined) opts[k] = typeof opts[k] === 'object' ? { ...opts[k], ...o[k] } : o[k]; } catch { /* defaults */ }
  const keep = () => localStorage.setItem(SKEY, JSON.stringify(opts));

  const engine = h('select', {}, h('option', { value: 'orca' }, 'ORCA'), h('option', { value: 'gaussian' }, 'Gaussian'), h('option', { value: 'xyz' }, 'xyz'));
  const scope = h('select', {}, h('option', { value: 'current' }, 'this structure'), h('option', { value: 'all' }, 'all snapshots'));
  engine.value = opts.engine; scope.value = opts.scope;
  const summary = h('div', { class: 'muted' });
  const settings = h('div');

  const field = (eng, key, label, attrs = {}) => {
    const inp = h('input', { type: 'text', value: opts[eng][key], ...attrs });
    inp.onchange = () => { opts[eng][key] = inp.value.trim() || DEFAULTS[eng][key]; inp.value = opts[eng][key]; keep(); describe(); };
    return h('label', { class: 'muted' }, label, inp);
  };
  // method: dropdown of the usual opt+freq levels, or a custom route/keyword line
  function methodPicker(eng) {
    const list = METHODS[eng];
    const custom = !list.includes(opts[eng].method);
    const sel = h('select', { style: 'flex:1;min-width:0;max-width:210px' }, ...list.map((m) => h('option', { value: m }, m + (m === DEFAULTS[eng].method ? ' (default)' : ''))), h('option', { value: '' }, 'custom…'));
    sel.value = custom ? '' : opts[eng].method;
    const txt = h('input', { type: 'text', value: custom ? opts[eng].method : '', placeholder: eng === 'orca' ? 'e.g. PBE0 D4 def2-SVP' : 'e.g. B3LYP/6-31G(d)', style: `flex:1;${custom ? '' : 'display:none'}` });
    sel.onchange = () => {
      txt.style.display = sel.value ? 'none' : '';
      if (sel.value) { opts[eng].method = sel.value; keep(); describe(); } else txt.focus();
    };
    txt.onchange = () => { if (txt.value.trim()) { opts[eng].method = txt.value.trim(); keep(); describe(); } };
    return [row(h('label', { class: 'muted' }, 'method'), sel), row(txt)];
  }
  function renderSettings() {
    const e = engine.value;
    if (e === 'xyz') { settings.replaceChildren(); return; }
    const res = h('input', { type: 'checkbox', checked: opts[e].resources });
    const resFields = row(field(e, 'nprocs', 'cores', { style: 'width:40px' }),
      e === 'orca' ? field(e, 'maxcore', 'MB/core', { style: 'width:60px' }) : field(e, 'mem', 'memory', { style: 'width:60px' }));
    resFields.style.display = opts[e].resources ? '' : 'none';
    res.onchange = () => { opts[e].resources = res.checked; resFields.style.display = res.checked ? '' : 'none'; keep(); };
    const note = e === 'orca' ? 'ORCA only reads these from the input' : 'off: pass g16 -p=… -m=… or set GAUSS_PDEF/GAUSS_MDEF';
    settings.replaceChildren(
      ...methodPicker(e),
      row(h('label', { class: 'muted', title: note }, res, 'cores and memory in the file')), resFields,
      row(btn('Defaults', () => { opts[e] = { ...DEFAULTS[e] }; keep(); renderSettings(); describe(); }, 'restore the default method and resources')));
  }

  const electrons = (m) => m.atoms.reduce((n, a) => n + (ELEMENTS[a.el]?.z ?? 0), 0) - m.charge;
  const parityOk = (m) => (electrons(m) + m.mult - 1) % 2 === 0;
  // what will be written for the structure on screen, so nothing about the job is a surprise
  function describe() {
    const m = core.mol;
    if (!m.atoms.length) { summary.textContent = 'nothing on screen'; return; }
    const solv = core.solvent ? (engine.value === 'orca' ? `CPCM ${core.solvent}` : `SMD ${core.solvent}`) : 'gas phase';
    const kind = isTS(m) ? `TS guess → ${engine.value === 'orca' ? 'OptTS' : 'opt=ts'} Freq` : 'minimum → Opt Freq';
    const parts = engine.value === 'xyz' ? [`${m.atoms.length} atoms`] : [kind, opts[engine.value].method, solv, `charge ${m.charge}, mult ${m.mult}`];
    summary.replaceChildren(parts.join(' · '), parityOk(m) ? '' : h('div', { class: 'warn' }, 'charge/multiplicity parity mismatch: fix before running'));
  }
  core.on('change', describe);
  engine.onchange = () => { opts.engine = engine.value; keep(); renderSettings(); describe(); };
  scope.onchange = () => { opts.scope = scope.value; keep(); };

  // {name, mol} for every structure being saved
  function structures() {
    const st = ctx.snapshotState?.() || { snaps: [], current: -1, edited: false };
    if (scope.value === 'all') {
      if (!st.snaps.length) throw new Error('no snapshots to save');
      return st.snaps.map((s) => ({ name: safeName(s.name), mol: s.mol, energy: s.energy, method: s.method }));
    }
    if (!core.mol.atoms.length) throw new Error('nothing on screen to save');
    const snap = st.current >= 0 && !st.edited ? st.snaps[st.current] : null;
    return [{ name: safeName(snap?.name || ctx.session?.active?.name || core.mol.title), mol: core.toJSON() }];
  }
  function files() {
    const list = structures();
    const e = engine.value;
    if (e === 'xyz') {
      const text = list.map((s) => xyzBlock(s.mol, s.energy != null ? `${s.name}  E=${s.energy.toFixed(8)} Eh [${s.method}]` : s.name)).join('');
      const base = list.length > 1 ? safeName(ctx.session?.active?.name) : list[0].name;
      return { name: `${base}.xyz`, text, list };
    }
    const seen = {};
    const out = list.map((s) => {
      const n = seen[s.name] = (seen[s.name] || 0) + 1; // repeated snapshot names stay distinct
      const name = n > 1 ? `${s.name}_${n}` : s.name;
      const o = { ...opts[e], name, solvent: core.solvent };
      return { name: `${name}.${e === 'orca' ? 'inp' : 'gjf'}`, text: e === 'orca' ? orcaInput(s.mol, o) : gaussianInput(s.mol, o), mol: s.mol };
    });
    return out.length === 1 ? { ...out[0], list } : { name: `${safeName(ctx.session?.active?.name)}_${e}.zip`, files: out, list };
  }
  function save() {
    try {
      const f = files();
      const bad = f.list.filter((s) => !parityOk(s.mol)).map((s) => s.name);
      if (bad.length && !confirm(`Charge/multiplicity parity mismatch in ${bad.join(', ')}. Save anyway?`)) return;
      download(f.name, f.files ? zip(f.files) : f.text);
      ui.status(`saved ${f.name}${f.files ? ` (${f.files.length} inputs)` : ''}`);
    } catch (e) { ui.error(e); }
  }
  function preview() {
    try {
      const f = files();
      const text = f.files ? f.files.map((x) => `==> ${x.name} <==\n${x.text}`).join('\n') : f.text;
      const m = document.getElementById('modal');
      m.replaceChildren(h('h3', {}, f.name), h('textarea', { readonly: true, spellcheck: 'false', class: 'mono', style: 'width:640px;height:420px;white-space:pre' }, text),
        row(btn('Close', () => m.classList.add('hidden')), btn('Save', () => { m.classList.add('hidden'); save(); })));
      m.classList.remove('hidden');
    } catch (e) { ui.error(e); }
  }
  window.addEventListener('keydown', (e) => {
    if ((e.ctrlKey || e.metaKey) && e.key.toLowerCase() === 's') { e.preventDefault(); save(); }
  });
  renderSettings(); describe();

  const exSel = h('select', { style: 'flex:1' }, h('option', { value: '' }, 'examples…'));
  const exMeta = h('div', { class: 'ex-meta' });
  fetch('/static/examples/index.json', { cache: 'no-cache' }).then((r) => r.json()).then((list) => {
    for (const it of list) exSel.append(h('option', { value: it.file }, it.name));
  }).catch(() => {});
  exSel.onchange = async () => {
    if (!exSel.value) return;
    try { await ctx.loadExample(exSel.value); } catch (e) { ui.error(e); }
    exSel.value = '';
  };
  ui.on('example', (d) => exMeta.replaceChildren(...exampleMeta(d)));
  body.append(
    row(btn('Open file…', () => file.click()), h('label', { class: 'muted' }, 'xyz charge', charge), file),
    h('div', { class: 'muted' }, 'or drop a file on the viewport'),
    h('div', { class: 'sub' }, 'Save for DFT'),
    row(engine, scope, btn('Save', save, 'download the input (Ctrl+S)'), btn('Preview', preview)),
    summary, settings,
    h('div', { class: 'sub' }, 'Examples'),
    row(exSel), exMeta,
  );
}

// Reaction, citation with DOI link, and what to expect from the method, shown under the picker.
function exampleMeta(d) {
  const m = d.meta || {};
  const out = [];
  if (m.rxn) out.push(h('div', { class: 'ex-rxn' }, m.rxn));
  if (m.title) {
    const cite = [m.journal, m.year].filter(Boolean).join(' ');
    const line = h('div', { class: 'ex-cite' }, m.title + (cite ? ` (${cite})` : ''));
    if (m.doi) line.append(h('br'), h('a', { href: `https://doi.org/${m.doi}`, target: '_blank', rel: 'noopener' }, `doi:${m.doi}`));
    out.push(line);
  }
  if (m.note) out.push(h('div', { class: 'ex-note' }, m.note));
  return out;
}
