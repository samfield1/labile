// Files: open (button or drag-drop onto the viewport), export, and the bundled examples
// (web/examples/*.json, built by examples/*/build.py) with their citation.
import { h, row, btn, download } from './util.js';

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

  const fmt = h('select', {}, ...['xyz', 'mol', 'molden', 'xtb', 'orca', 'gaussian'].map((f) => h('option', { value: f }, f)));
  const exp = async () => {
    try {
      const text = await post('/api/export', { molecule: core.toJSON(), fmt: fmt.value, restraints: core.restraints, method: core.method });
      const ext = { xtb: 'inp', orca: 'inp', gaussian: 'gjf' }[fmt.value] || fmt.value;
      download(`labile.${ext}`, text);
    } catch (e) { ui.error(e); }
  };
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
    row(fmt, btn('Export', exp)),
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
