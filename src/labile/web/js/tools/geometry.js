// Geometry: GaussView-style edit-by-number for the selected bond length / angle / dihedral.
//
// Pick 2, 3 or 4 atoms in order. Type a value and press Enter (one undo step); Esc reverts.
// With 2–4 atoms selected you can just start typing a number anywhere: the value box takes it.
// Each terminal atom has its own SmartSlide displacement setting, as in GaussView:
//   length:          Translate Group · Translate Atom · Fixed
//   angle/dihedral:  Rotate Group · Rotate Atom · Translate Group · Fixed
// For two atoms the bond order is a separate field. Order and length are independent: changing
// one never moves the other. "Snap to Pauling" applies the fitted length on request.
// Also the modal Modify dialog that the GaussView scheme opens when its tools have enough atoms.
import { h, row, btn, paulingDistance } from './util.js';

const RANGE = { distance: [0.5, 6, 0.005], angle: [0, 180, 0.1], dihedral: [-180, 180, 0.5] };
const END_OPTS = {
  distance: [['group', 'Translate Group'], ['atom', 'Translate Atom'], ['fixed', 'Fixed']],
  angle: [['rotgroup', 'Rotate Group'], ['rotatom', 'Rotate Atom'], ['transgroup', 'Translate Group'], ['fixed', 'Fixed']],
};
END_OPTS.dihedral = END_OPTS.angle;
const fmt = (kind, x) => x.toFixed(kind === 'distance' ? 3 : 1);

// GaussView's default: the smaller side moves as a group, the other end is fixed
function defaultEnds(core, kind, ids) {
  const a = ids[0], z = ids[ids.length - 1];
  const group = kind === 'distance' ? 'group' : 'rotgroup';
  let nA, nZ;
  if (kind === 'dihedral') {
    const [, b, c] = ids;
    nA = core.fragmentOf(b, { cut: [b, c] }).length;
    nZ = core.fragmentOf(c, { cut: [b, c] }).length;
  } else {
    nA = core.endGroup(a, ids[1]).length;
    nZ = core.endGroup(z, ids[ids.length - 2]).length;
  }
  return nZ <= nA ? { a: 'fixed', b: group } : { a: group, b: 'fixed' };
}

function editor(ctx, ids, { onClose, memo } = {}) {
  const { core, ui, viewer } = ctx;
  const m = core.measure(ids);
  if (!m) return { el: h('div', { class: 'muted' }, 'Select 2, 3 or 4 atoms (in order) to edit a length, angle or dihedral.') };
  const kind = m.kind;
  const [lo, hi, step] = RANGE[kind];
  const name = (i) => core.mol.atoms[i].el + (i + 1);
  const label = ids.map(name).join('–');
  const num = h('input', { type: 'number', step, value: fmt(kind, m.value), class: 'geo-value', title: 'type a value, Enter applies, Esc reverts' });
  const slider = h('input', { type: 'range', min: lo, max: hi, step, value: m.value });

  // per-end displacement; remembered per measurement so a re-render (e.g. order change) keeps it
  const key = ids.join('-');
  const ends = memo?.get(key) ?? defaultEnds(core, kind, ids);
  memo?.set(key, ends);
  const endSel = (which, atom) => {
    const s = h('select', { title: `how ${name(atom)} moves` },
      ...END_OPTS[kind].map(([val, text]) => h('option', { value: val, selected: ends[which] === val }, text)));
    s.onchange = () => { ends[which] = s.value; };
    return s;
  };
  const selA = endSel('a', ids[0]);
  const selZ = endSel('b', ids[ids.length - 1]);

  // one undo step per edit session; Esc undoes the session
  let open = false;
  const apply = (val) => {
    if (!Number.isFinite(val)) return;
    if (!open) { core.checkpoint(`set ${kind}`); open = true; }
    const mode = { ...ends };
    if (kind === 'distance') core.setDistance(ids[0], ids[1], val, mode);
    if (kind === 'angle') core.setAngle(ids[0], ids[1], ids[2], val, mode);
    if (kind === 'dihedral') core.setDihedral(ids[0], ids[1], ids[2], ids[3], val, mode);
  };
  const commit = () => { open = false; };
  const revert = () => { if (open) { core.undo(); open = false; } update(true); };
  const update = (force = false) => {
    const now = core.measure(ids);
    if (!now) return;
    if (force || document.activeElement !== num) num.value = fmt(kind, now.value);
    slider.value = now.value;
  };

  num.addEventListener('keydown', (e) => {
    if (e.key === 'Enter') { e.preventDefault(); apply(parseFloat(num.value)); commit(); update(true); num.select(); ui.status(`${kind} ${label} = ${num.value} ${m.unit}`); }
    if (e.key === 'Escape') { e.preventDefault(); e.stopPropagation(); revert(); num.blur(); }
  });
  num.addEventListener('blur', () => { if (!open) update(true); });
  slider.oninput = () => { apply(parseFloat(slider.value)); num.value = fmt(kind, +slider.value); };
  slider.onchange = commit;

  const k = h('input', { type: 'number', step: 0.5, value: kind === 'distance' ? 10 : 2, title: 'force constant (eV/Å² or eV/rad²)' });
  const pin = btn('Pin as restraint', () => {
    core.addRestraint({ kind, atoms: [...ids], target: parseFloat(num.value), k: parseFloat(k.value) });
    ui.status(`restraint ${kind} ${label} = ${num.value}${m.unit}`);
  });

  const extra = [];
  if (kind === 'dihedral') {
    extra.push(row(btn('Newman', () => viewer.viewDown(core.pos(ids[1]), core.pos(ids[2])), `look down ${name(ids[1])}→${name(ids[2])}`),
      btn('Newman ⇄', () => viewer.viewDown(core.pos(ids[2]), core.pos(ids[1])), `look down ${name(ids[2])}→${name(ids[1])}`)));
  }
  if (kind === 'distance') {
    const [a, b] = ids;
    const ord = h('input', { type: 'number', step: 0.05, min: 0, max: 4, value: core.order(a, b), class: 'geo-order', title: 'bond order (float). Does not move atoms.' });
    ord.addEventListener('keydown', (e) => { if (e.key === 'Enter') { e.preventDefault(); core.setOrder(a, b, parseFloat(ord.value)); } });
    ord.onchange = () => core.setOrder(a, b, parseFloat(ord.value));
    const snap = btn('Snap to Pauling length', () => {
      const o = core.order(a, b);
      if (!(o > 0)) { ui.status('no bond: set an order first', 'warn'); return; }
      const target = paulingDistance(core.mol.atoms[a].el, core.mol.atoms[b].el, o);
      apply(target); commit(); update(true);
      ui.status(`${label}: order ${o} → Pauling ${target.toFixed(3)} Å`);
    }, 'set the length from the fitted Pauling relation for the current order, using the end settings above');
    extra.push(
      row(h('span', { class: 'muted' }, 'bond order'), ord, snap),
      row(...[0, 0.25, 0.5, 0.75, 1, 1.5, 2, 3].map((o) => btn(String(o), () => core.setOrder(a, b, o)))),
    );
  }

  const el = h('div', {},
    row(h('b', {}, `${kind} ${label}`), h('span', { class: 'muted' }, m.unit)),
    row(num, slider),
    row(h('label', { class: 'muted' }, name(ids[0]), selA), h('label', { class: 'muted' }, name(ids[ids.length - 1]), selZ)),
    ...extra,
    row(pin, h('label', { class: 'muted' }, 'k', k), onClose ? btn('Close', onClose) : null));
  return { el, update, focus: (ch) => { num.focus(); num.value = ch ?? num.value; if (ch === undefined) num.select(); } };
}

export function mount(ctx, body) {
  const { core, ui } = ctx;
  let current = null;
  const memo = new Map();
  const render = () => {
    const ids = core.selectionOrdered();
    body.innerHTML = '';
    current = null;
    if (ids.length >= 2 && ids.length <= 4) {
      current = editor(ctx, ids, { memo });
      body.append(current.el);
    } else {
      body.append(h('div', { class: 'muted' }, ids.length ? `${ids.length} atoms selected. Select 2–4 atoms in order to edit a coordinate.` : 'Click atoms in order (shift/ctrl adds) to measure and edit. Pick 2 = length, 3 = angle, 4 = dihedral, then type the value.'));
      if (ids.length) body.append(row(
        btn('Center on selection', () => { ctx.viewer.target.set(...core.centroid(ids)); ctx.viewer.camera.lookAt(ctx.viewer.target); }),
      ));
    }
  };
  core.on('select', render);
  core.on('change', (d) => {
    if (d?.topology) render();
    else if (d?.geometry) current?.update?.();
  });
  render();

  // edit-by-number from anywhere: with 2–4 atoms picked, typing a number goes to the value box
  ui.on('key', (e) => {
    if (!current?.focus || !/^[0-9.\-]$/.test(e.key)) return;
    e.preventDefault();
    current.focus(e.key);
  });

  // GaussView Modify dialog
  ui.openModify = (ids) => {
    const modal = document.getElementById('modal');
    modal.innerHTML = '';
    const close = () => { modal.classList.add('hidden'); core.clearSelection(); };
    modal.append(h('h3', {}, 'Modify'), editor(ctx, ids, { onClose: close }).el);
    modal.classList.remove('hidden');
  };
}
