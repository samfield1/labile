// File menu: open (dialog, drag-drop onto the viewport), Save for ORCA / Gaussian / xyz (the
// input writers are in export.js and run in the browser), the bundled examples, image and Molden.
// Registers actions on ctx.actions; the menus in app.js point at them.
import { h, row, download } from './util';
import { ELEMENTS } from '../core';
import { DEFAULTS, isTS, orcaInput, gaussianInput, xyzBlock, safeName, zip } from '../export';
import { dialog, closeDialog } from '../dialog';
import type { Ctx } from '../types';
import type { MolLike } from '../export';

const NO_CHARGE = new Set(['xyz', 'smi']); // formats that do not carry a charge: ask, never guess
const ENGINES: Record<string, string> = { orca: 'ORCA', gaussian: 'Gaussian', xyz: 'xyz' };

export function setupFiles(ctx: Ctx) {
  const { core, post, ui, viewer } = ctx;

  // ---- open -------------------------------------------------------------------------------------
  const picker = h('input', { type: 'file', accept: '.xyz,.mol,.sdf,.mol2,.pdb,.cdxml,.smi', style: 'display:none' });
  document.body.append(picker);
  async function load(name: string, text: string, charge: number | undefined, mult: number) {
    const fmt = name.split('.').pop()!.toLowerCase();
    try {
      const m = await post('/api/load', { text, fmt, charge, mult, title: name });
      core.setMolecule(m);
      viewer.fit();
      ui.status(`opened ${name}: ${m.atoms.length} atoms, charge ${m.charge}, multiplicity ${m.mult}`);
    } catch (e) { ui.error(e); }
  }
  function openText(name: string, text: string) {
    const fmt = name.split('.').pop()!.toLowerCase();
    if (!NO_CHARGE.has(fmt)) return load(name, text, undefined, 1);
    const q = h('input', { type: 'number', step: 1, value: 0 });
    const mu = h('input', { type: 'number', step: 1, min: 1, value: 1 });
    dialog({
      title: `Open ${name}`,
      body: [h('div', { class: 'muted' }, `${fmt} files do not record a charge. Enter it; labile never guesses.`),
        h('div', { class: 'field' }, h('span', {}, 'Charge'), q), h('div', { class: 'field' }, h('span', {}, 'Multiplicity'), mu)],
      actions: [{ label: 'Open', primary: true, run: () => load(name, text, parseInt(q.value, 10) || 0, Math.max(1, parseInt(mu.value, 10) || 1)) }],
    });
  }
  picker.onchange = async () => { const f = picker.files![0]; if (f) openText(f.name, await f.text()); picker.value = ''; };
  const vp = document.getElementById('viewport');
  vp!.addEventListener('dragover', (e) => e.preventDefault());
  vp!.addEventListener('drop', async (e: DragEvent) => { e.preventDefault(); const f = e.dataTransfer!.files[0]; if (f) openText(f.name, await f.text()); });

  // ---- examples ---------------------------------------------------------------------------------
  let examples: any[] = [];
  fetch(`${import.meta.env.BASE_URL}examples/index.json`, { cache: 'no-cache' }).then((r) => r.json()).then((l) => { examples = l; }).catch(() => {});
  const exampleItems = () => (examples.length
    ? examples.map((it) => ({ label: it.name, run: () => ctx.loadExample(it.file).catch((e: any) => ui.error(e)) }))
    : [{ note: 'no examples' }]);

  // ---- save for DFT -----------------------------------------------------------------------------
  const SKEY = 'labile.export.v1';
  const opts: Record<string, any> = { engine: 'orca', scope: 'current', orca: { ...DEFAULTS.orca }, gaussian: { ...DEFAULTS.gaussian } };
  try {
    const o = JSON.parse(localStorage.getItem(SKEY) as string);
    if (o) for (const k of Object.keys(opts)) if (o[k] !== undefined) opts[k] = typeof opts[k] === 'object' ? { ...opts[k], ...o[k] } : o[k];
  } catch { /* defaults */ }
  const keep = () => localStorage.setItem(SKEY, JSON.stringify(opts));

  const electrons = (m: MolLike) => m.atoms.reduce((n, a) => n + (ELEMENTS[a.el]?.z ?? 0), 0) - m.charge;
  const parityOk = (m: MolLike) => (electrons(m) + m.mult - 1) % 2 === 0;

  // {name, mol, energy, method} for every structure being saved
  function structures(scope: string): Array<{ name: string; mol: any; energy?: number | null; method?: string | null }> {
    const st = ctx.snapshotState?.() || { snaps: [], current: -1, edited: false };
    if (scope === 'all') {
      if (!st.snaps.length) throw new Error('no snapshots to save');
      return st.snaps.map((s: any) => ({ name: safeName(s.name), mol: s.mol, energy: s.energy, method: s.method }));
    }
    if (!core.mol.atoms.length) throw new Error('nothing on screen to save');
    const snap = st.current >= 0 && !st.edited ? st.snaps[st.current] : null;
    return [{ name: safeName(snap?.name || ctx.session?.active?.name || core.mol.title), mol: core.toJSON() }];
  }
  function files(engine: string, scope: string): { name: string; text?: string; files?: Array<{ name: string; text: string; mol: any }>; mol?: any; list: ReturnType<typeof structures> } {
    const list = structures(scope);
    if (engine === 'xyz') {
      const text = list.map((s) => xyzBlock(s.mol, s.energy != null ? `${s.name}  E=${s.energy.toFixed(8)} Eh [${s.method}]` : s.name)).join('');
      const base = list.length > 1 ? safeName(ctx.session?.active?.name) : list[0].name;
      return { name: `${base}.xyz`, text, list };
    }
    const seen: Record<string, number> = {};
    const out = list.map((s) => {
      const n = seen[s.name] = (seen[s.name] || 0) + 1; // repeated snapshot names stay distinct
      const name = n > 1 ? `${s.name}_${n}` : s.name;
      const o = { ...opts[engine], name, solvent: core.solvent };
      return { name: `${name}.${engine === 'orca' ? 'inp' : 'gjf'}`, text: engine === 'orca' ? orcaInput(s.mol, o) : gaussianInput(s.mol, o), mol: s.mol };
    });
    return out.length === 1 ? { ...out[0], list } : { name: `${safeName(ctx.session?.active?.name)}_${engine}.zip`, files: out, list };
  }
  function write(engine: string, scope: string) {
    const f = files(engine, scope);
    const bad = f.list.filter((s) => !parityOk(s.mol)).map((s) => s.name);
    if (bad.length && !confirm(`Charge/multiplicity parity mismatch in ${bad.join(', ')}. Save anyway?`)) return;
    download(f.name, f.files ? zip(f.files) : f.text!);
    ui.status(`saved ${f.name}${f.files ? ` (${f.files.length} inputs)` : ''}`);
  }

  // the Save dialog: scope, what will be written, method and resources, a live preview
  function saveDialog(engine: string = opts.engine): void {
    opts.engine = engine; keep();
    const nSnaps = ctx.snapshotState?.().snaps.length ?? 0;
    let scope = opts.scope === 'all' && nSnaps ? 'all' : 'current';
    const preview = h('textarea', { readonly: true, spellcheck: 'false', rows: 14 });
    const summary = h('div', { class: 'muted' });
    const radio = (value: string, label: string, disabled = false) => {
      const r = h('input', { type: 'radio', name: 'scope', value, checked: scope === value, disabled });
      r.onchange = () => { scope = value; opts.scope = value; keep(); refresh(); };
      return h('label', {}, r, label);
    };
    const field = (key: string, label: string, attrs: Record<string, any> = {}) => {
      const inp = h('input', { type: 'text', value: opts[engine][key], ...attrs });
      inp.oninput = () => { opts[engine][key] = inp.value.trim() || (DEFAULTS as any)[engine][key]; keep(); refresh(); };
      return h('div', { class: 'field' }, h('span', {}, label), inp);
    };
    const body: any[] = [
      h('div', { class: 'radio' }, radio('current', 'Structure on screen'), radio('all', `All snapshots (${nSnaps})`, !nSnaps)),
    ];
    if (engine !== 'xyz') {
      const res = h('input', { type: 'checkbox', checked: opts[engine].resources });
      const resFields = h('div', { class: 'row' },
        field('nprocs', 'Cores', { style: 'width:60px' }),
        engine === 'orca' ? field('maxcore', 'MB/core', { style: 'width:80px' }) : field('mem', 'Memory', { style: 'width:80px' }));
      resFields.style.display = opts[engine].resources ? '' : 'none';
      res.onchange = () => { opts[engine].resources = res.checked; resFields.style.display = res.checked ? '' : 'none'; keep(); refresh(); };
      const note = engine === 'orca' ? 'ORCA reads cores and memory only from the input file.'
        : 'Off: pass g16 -p=… -m=… or set GAUSS_PDEF / GAUSS_MDEF.';
      body.push(field('method', 'Method', { style: 'width:240px' }),
        h('label', { class: 'inline', title: note }, res, 'Cores and memory in the file'), resFields,
        h('div', { class: 'faint' }, note));
    }
    body.push(summary, preview);
    function refresh() {
      try {
        const f = files(engine, scope);
        const m = scope === 'all' ? null : core.mol;
        const solv = core.solvent ? (engine === 'orca' ? `CPCM ${core.solvent}` : `SMD ${core.solvent}`) : 'gas phase';
        const kind = m ? (isTS(m) ? `TS guess → ${engine === 'orca' ? 'OptTS Freq' : 'opt=ts freq'}` : 'minimum → Opt Freq') : 'job type per structure';
        summary.replaceChildren(
          engine === 'xyz' ? `${f.list.length} structure${f.list.length > 1 ? 's' : ''} → ${f.name}`
            : `${kind} · ${opts[engine].method} · ${solv}${m ? ` · charge ${m.charge}, multiplicity ${m.mult}` : ''} → ${f.name}`,
          f.list.some((s) => !parityOk(s.mol)) ? h('div', { class: 'warn' }, 'Charge/multiplicity parity mismatch: fix before running.') : '');
        preview.value = f.files ? f.files.map((x) => `==> ${x.name} <==\n${x.text}`).join('\n') : f.text!;
      } catch (e: any) { summary.textContent = e.message; preview.value = ''; }
    }
    dialog({ title: `Save for ${ENGINES[engine]}`, body, width: 640,
      actions: [{ label: 'Save', primary: true, run: () => { try { write(engine, scope); } catch (e) { ui.error(e); } } },
        engine !== 'xyz' ? { label: 'Defaults', keepOpen: true, run: () => { opts[engine] = { ...(DEFAULTS as any)[engine] }; keep(); saveDialog(engine); } } : null].filter(Boolean) as any[] });
    refresh();
  }

  // ---- image and Molden -------------------------------------------------------------------------
  const saveImage = () => download(`${safeName(ctx.session?.active?.name)}.png`, viewer.screenshot());
  async function exportMolden() {
    try {
      if (!core.mol.atoms.length) throw new Error('nothing on screen');
      const text = await post('/api/export', { molecule: core.toJSON(), fmt: 'molden', method: core.method });
      download(`${safeName(ctx.session?.active?.name)}.molden`, text);
      ui.status('saved Molden (GFN2-xTB orbitals)');
    } catch (e) { ui.error(e); }
  }

  Object.assign(ctx.actions, {
    open: { label: 'Open…', key: 'Ctrl+O', run: () => picker.click() },
    saveOrca: { label: 'Save for ORCA…', key: 'Ctrl+S', run: () => saveDialog('orca') },
    saveGaussian: { label: 'Save for Gaussian…', run: () => saveDialog('gaussian') },
    saveXyz: { label: 'Save xyz…', run: () => saveDialog('xyz') },
    saveImage: { label: 'Save image (PNG)', run: saveImage },
    exportMolden: { label: 'Export orbitals (Molden)', run: exportMolden },
  });
  ctx.exampleItems = exampleItems;
  ctx.closeDialog = closeDialog;
  return { saveDialog, row };
}

// Reaction, citation with DOI link, and what to expect from the method (example sessions)
export function exampleMeta(d: any): HTMLElement[] {
  const m = d?.meta || {};
  const out: HTMLElement[] = [];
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
