// Restraints list: user-pinned lengths/angles/dihedrals. Partial bonds add their own distance
// restraints server-side during Quick clean; those are not listed here.
import { h, row, btn } from './util.js';

export function mount(ctx, body) {
  const { core } = ctx;
  const list = h('div');
  function render() {
    list.innerHTML = '';
    if (!core.restraints.length) { list.append(h('div', { class: 'muted' }, 'None. Select atoms → Geometry → Pin as restraint.')); return; }
    const t = h('table', { class: 't' }, h('tr', {}, h('th', {}, 'kind'), h('th', {}, 'atoms'), h('th', {}, 'target'), h('th', {}, 'k'), h('th', {}, '')));
    core.restraints.forEach((r, idx) => {
      const tgt = h('input', { type: 'number', step: r.kind === 'distance' ? 0.01 : 1, value: r.target, style: 'width:64px' });
      tgt.onchange = () => { r.target = parseFloat(tgt.value); core.emit('restraints'); };
      const k = h('input', { type: 'number', step: 0.5, value: r.k, style: 'width:48px' });
      k.onchange = () => { r.k = parseFloat(k.value); };
      t.append(h('tr', {}, h('td', {}, r.kind), h('td', {}, r.atoms.map((a) => a + 1).join('-')), h('td', {}, tgt), h('td', {}, k),
        h('td', {}, btn('✕', () => core.removeRestraint(idx)))));
    });
    list.append(t);
  }
  core.on('restraints', render);
  core.on('change', render);
  body.append(list, row(btn('Clear all', () => { core.checkpoint('clear restraints'); core.restraints = []; core.emit('restraints'); })));
  render();
}
