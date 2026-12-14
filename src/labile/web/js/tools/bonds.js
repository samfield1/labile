// Partial bonds: every non-integer bond with an order slider, its Pauling target length, the
// current length, and the last computed Wiberg order. Buttons move between the three.
import { h, row, btn, paulingDistance, paulingOrder, PAULING } from './util.js';
import { distance } from '../core.js';

export function mount(ctx, body) {
  const { core, ui } = ctx;
  const list = h('div');
  const cInput = h('input', { type: 'number', step: 0.05, value: PAULING.c, title: "Pauling c (Å): r = r1 − c·ln(n). 0.3 is Pauling's value for integer orders" });
  cInput.onchange = () => { PAULING.c = parseFloat(cInput.value) || 0.3; render(); };
  const showAll = h('input', { type: 'checkbox' });
  showAll.onchange = () => render();
  function render() {
    list.innerHTML = '';
    const rows = core.mol.bonds
      .map((b, k) => ({ ...b, k }))
      .filter((b) => showAll.checked || Math.abs(b.order - Math.round(b.order)) > 0.01 || b.order < 0.95);
    if (!rows.length) {
      list.append(h('div', { class: 'muted' }, 'No partial bonds. Make one: drag atom→atom (+1), right-drag (−0.5), or wheel over a bond (±0.05).'));
      return;
    }
    const t = h('table', { class: 't' }, h('tr', {}, h('th', {}, 'bond'), h('th', {}, 'order'), h('th', {}, 'r'), h('th', {}, 'target'), h('th', {}, 'W')));
    for (const b of rows) {
      const A = core.mol.atoms[b.i], B = core.mol.atoms[b.j];
      const r = distance(core.pos(b.i), core.pos(b.j));
      const tgt = paulingDistance(A.el, B.el, b.order);
      const w = core.wbo?.get(`${Math.min(b.i, b.j)}-${Math.max(b.i, b.j)}`);
      const tr = h('tr', { class: 'click', onclick: () => core.select([b.i, b.j]) },
        h('td', {}, `${A.el}${b.i + 1}–${B.el}${b.j + 1}`), h('td', {}, b.order.toFixed(2)), h('td', {}, r.toFixed(2)),
        h('td', { class: Math.abs(r - tgt) > 0.15 ? 'warn' : '' }, tgt.toFixed(2)), h('td', {}, w === undefined ? '' : w.toFixed(2)));
      t.append(tr);
      const s = h('input', { type: 'range', min: 0, max: 3, step: 0.05, value: b.order });
      let cp = false;
      s.oninput = () => { if (!cp) { core.checkpoint('order'); cp = true; } core.setOrder(b.i, b.j, parseFloat(s.value), { checkpoint: false }); };
      s.onchange = () => { cp = false; };
      t.append(h('tr', {}, h('td', { colspan: 5 }, s)));
    }
    list.append(t);
  }
  core.on('change', (d) => { if (!d?.geometry || list.childElementCount < 2) render(); else render(); });
  ctx.ui.on('wbo', render);
  body.append(
    row(h('label', { class: 'muted' }, 'Pauling c', cInput), h('label', { class: 'muted' }, showAll, 'all bonds')),
    list,
    row(
      btn('Snap lengths → orders', () => {
        core.checkpoint('snap lengths');
        for (const b of core.mol.bonds) {
          if (b.order >= 0.95 && Math.abs(b.order - Math.round(b.order)) < 0.01) continue;
          const A = core.mol.atoms[b.i], B = core.mol.atoms[b.j];
          core.setDistance(b.i, b.j, paulingDistance(A.el, B.el, b.order), 'both');
        }
      }, 'move atoms so each partial bond has its Pauling length (rigid, no energy)'),
      btn('Orders ← lengths', () => {
        core.checkpoint('orders from lengths');
        for (const b of core.mol.bonds) {
          if (b.order >= 0.95 && Math.abs(b.order - Math.round(b.order)) < 0.01) continue;
          const A = core.mol.atoms[b.i], B = core.mol.atoms[b.j];
          b.order = Math.round(Math.min(3, paulingOrder(A.el, B.el, distance(core.pos(b.i), core.pos(b.j)))) * 100) / 100;
        }
        core.emit('change', { topology: true });
      }, 'inverse Pauling from current distances'),
    ),
    row(
      btn('Orders ← Wiberg', () => {
        if (!core.wbo) return ui.status('run a single point first', 'warn');
        core.checkpoint('orders from Wiberg');
        const bonds = [];
        for (const [key, w] of core.wbo) { if (w < 0.1) continue; const [i, j] = key.split('-').map(Number); bonds.push({ i, j, order: Math.round(w * 100) / 100 }); }
        core.mol.bonds = bonds;
        core.emit('change', { topology: true });
        ui.status(`bond table replaced by ${bonds.length} Wiberg orders (${core.method}); method-dependent, see bonds.py`);
      }, 'replace the drawn bond table with computed Wiberg/Mayer orders'),
    ),
  );
  render();
}
