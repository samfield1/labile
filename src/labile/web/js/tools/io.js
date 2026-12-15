// Files: open (button or drag-drop onto the viewport) and export.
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
  body.append(
    row(btn('Open file…', () => file.click()), h('label', { class: 'muted' }, 'xyz charge', charge), file),
    h('div', { class: 'muted' }, 'or drop a file on the viewport'),
    row(fmt, btn('Export', exp)),
    row(btn('Load example', () => ctx.loadDefault?.(), 'Domino Michael / aldol (Chem. Sci. 2025, 16, 15707): SM, kinetic and thermal TS and products. Replaces the snapshot list.')),
  );
}
