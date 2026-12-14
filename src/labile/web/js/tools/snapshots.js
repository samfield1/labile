// Snapshots: store geometries with their energies, compare in kcal/mol (same method only),
// restore any of them. The quick way to get a barrier: snapshot reactants, build TS, compare.
import { h, row, btn } from './util.js';

export function mount(ctx, body) {
  const { core, ui } = ctx;
  const snaps = [];
  ctx.snapshots = snaps;
  const list = h('div');
  let ref = 0;
  function render() {
    list.innerHTML = '';
    if (!snaps.length) { list.append(h('div', { class: 'muted' }, 'Store the current structure (energy is taken from the last single point / optimisation).')); return; }
    const t = h('table', { class: 't' }, h('tr', {}, h('th', {}, 'name'), h('th', {}, 'E (Eh)'), h('th', {}, 'ΔE kcal'), h('th', {}, '')));
    snaps.forEach((s, k) => {
      const r = snaps[ref];
      const same = r && r.method === s.method && r.formula === s.formula;
      const d = same && s.energy !== null && r.energy !== null ? ((s.energy - r.energy) * 627.509).toFixed(2) : (r && r.method !== s.method ? 'method≠' : '');
      t.append(h('tr', { class: 'click' + (k === ref ? ' sel' : '') },
        h('td', { onclick: () => { core.setMolecule(s.mol, { label: 'restore snapshot' }); core.restraints = JSON.parse(JSON.stringify(s.restraints)); } }, s.name),
        h('td', {}, s.energy === null ? '—' : s.energy.toFixed(5)), h('td', {}, d),
        h('td', {}, btn('ref', () => { ref = k; render(); }), btn('✕', () => { snaps.splice(k, 1); ref = 0; render(); }))));
    });
    list.append(t, h('div', { class: 'muted' }, `ΔE relative to the highlighted row; method ${snaps[ref]?.method || ''}. Only compared within one method and composition.`));
  }
  const name = h('input', { type: 'text', placeholder: 'name', style: 'flex:1' });
  const store = () => {
    const formula = core.mol.atoms.map((a) => a.el).sort().join('');
    snaps.push({ name: name.value || `snap ${snaps.length + 1}`, mol: core.toJSON(), restraints: JSON.parse(JSON.stringify(core.restraints)),
      energy: core.energy?.hartree ?? null, method: core.energy?.method ?? core.method, formula });
    name.value = '';
    render();
    ui.status('snapshot stored' + (core.energy ? '' : ' (no energy yet: run a single point first)'));
  };
  ctx.storeSnapshot = (n) => { name.value = n; store(); };
  body.append(row(name, btn('Store', store)), list);
  render();
}
