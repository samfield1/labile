// Geometry: GaussView-style editing of the selected bond length / angle / dihedral, with a choice
// of which fragment moves, a slider, and "pin as restraint". Also the modal Modify dialog the
// GaussView scheme opens when its Modify tools have picked enough atoms.
import { h, row, btn } from './util.js';

const RANGE = { distance: [0.5, 6, 0.005], angle: [0, 180, 0.1], dihedral: [-180, 180, 0.5] };

function editor(ctx, ids, { onClose } = {}) {
  const { core, ui } = ctx;
  const m = core.measure(ids);
  if (!m) return h('div', { class: 'muted' }, 'Select 2, 3 or 4 atoms (in order) to edit a length, angle or dihedral.');
  const [lo, hi, step] = RANGE[m.kind];
  const label = ids.map((i) => core.mol.atoms[i].el + (i + 1)).join('–');
  const num = h('input', { type: 'number', step, value: m.value.toFixed(m.kind === 'distance' ? 3 : 1) });
  const slider = h('input', { type: 'range', min: lo, max: hi, step, value: m.value });
  const mode = h('select', {},
    h('option', { value: 'auto' }, 'move smaller side'),
    h('option', { value: 'b' }, `move ${core.mol.atoms[ids[ids.length - 1]].el}${ids[ids.length - 1] + 1} side`),
    h('option', { value: 'a' }, `move ${core.mol.atoms[ids[0]].el}${ids[0] + 1} side`),
    h('option', { value: 'both' }, 'move both sides'));
  let checkpointed = false;
  const apply = (val) => {
    if (!checkpointed) { core.checkpoint(`set ${m.kind}`); checkpointed = true; }
    const md = mode.value;
    if (m.kind === 'distance') core.setDistance(ids[0], ids[1], val, md);
    if (m.kind === 'angle') core.setAngle(ids[0], ids[1], ids[2], val, md);
    if (m.kind === 'dihedral') core.setDihedral(ids[0], ids[1], ids[2], ids[3], val, md);
  };
  num.onchange = () => { apply(parseFloat(num.value)); slider.value = num.value; checkpointed = false; };
  slider.oninput = () => { apply(parseFloat(slider.value)); num.value = (+slider.value).toFixed(m.kind === 'distance' ? 3 : 1); };
  slider.onchange = () => { checkpointed = false; };
  const k = h('input', { type: 'number', step: 0.5, value: m.kind === 'distance' ? 10 : 2, title: 'force constant (eV/Å² or eV/rad²)' });
  const pin = btn('Pin as restraint', () => {
    core.addRestraint({ kind: m.kind, atoms: [...ids], target: parseFloat(num.value), k: parseFloat(k.value) });
    ui.status(`restraint ${m.kind} ${label} = ${num.value}${m.unit}`);
  });
  const bondBtns = [];
  if (m.kind === 'distance') {
    const [a, b] = ids;
    bondBtns.push(row(
      h('span', { class: 'muted' }, 'bond order'),
      ...[0, 0.25, 0.5, 0.75, 1, 1.5, 2, 3].map((o) => btn(String(o), () => core.setOrder(a, b, o))),
    ));
  }
  return h('div', {},
    row(h('b', {}, `${m.kind} ${label}`), h('span', { class: 'muted' }, m.unit)),
    row(num, mode), slider, row(pin, h('label', { class: 'muted' }, 'k', k), onClose ? btn('Close', onClose) : null),
    ...bondBtns);
}

export function mount(ctx, body) {
  const { core, ui } = ctx;
  const render = () => {
    const ids = core.selectionOrdered();
    body.innerHTML = '';
    if (ids.length >= 2 && ids.length <= 4) body.append(editor(ctx, ids));
    else {
      body.append(h('div', { class: 'muted' }, ids.length ? `${ids.length} atoms selected. Select 2–4 atoms in order to edit a coordinate.` : 'Click atoms in order (shift/ctrl adds) to measure and edit. Pick 2 = length, 3 = angle, 4 = dihedral.'));
      if (ids.length) body.append(row(
        btn('Center on selection', () => { ctx.viewer.target.set(...core.centroid(ids)); ctx.viewer.camera.lookAt(ctx.viewer.target); }),
        btn('Freeze (restrain xyz)', () => ui.status('freezing: use Restraints → pin distances; Cartesian freeze is on the Compute panel')),
      ));
    }
  };
  core.on('select', render);
  core.on('change', (d) => { if (d?.topology) render(); });
  render();
  // GaussView Modify dialog
  ui.openModify = (ids) => {
    const modal = document.getElementById('modal');
    modal.innerHTML = '';
    const close = () => { modal.classList.add('hidden'); core.clearSelection(); };
    modal.append(h('h3', {}, 'Modify'), editor(ctx, ids, { onClose: close }));
    modal.classList.remove('hidden');
  };
}
