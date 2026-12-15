// Geometry: GaussView-style edit-by-number for the selected bond length / angle / dihedral.
//
// Pick 2, 3 or 4 atoms in order. Type a value and press Enter (one undo step); Esc reverts.
// With 2–4 atoms selected you can just start typing a number anywhere: the value box takes it.
// Each terminal atom has its own SmartSlide displacement setting, as in GaussView:
//   length:          Translate Group · Translate Atom · Fixed
//   angle/dihedral:  Rotate Group · Rotate Atom · Translate Group · Fixed
// For two atoms the bond order is a separate field. Order and length are independent: changing
// one never moves the other. Order and length share one formula (engine/bondlength.ts).
// Also the modal Modify dialog that the GaussView scheme opens when its tools have enough atoms.
import { h, row, btn } from './util';
import { hasTsData } from '../core';
import { dialog } from '../dialog';
import type { ToolMount, Ctx } from '../types';
import type { EditorCore } from '../core';

const RANGE: Record<string, number[]> = { distance: [0.5, 6, 0.005], angle: [0, 180, 0.1], dihedral: [-180, 180, 0.5] };
const END_OPTS: Record<string, string[][]> = {
  distance: [['group', 'Translate Group'], ['atom', 'Translate Atom'], ['fixed', 'Fixed']],
  angle: [['rotgroup', 'Rotate Group'], ['rotatom', 'Rotate Atom'], ['transgroup', 'Translate Group'], ['fixed', 'Fixed']],
};
END_OPTS.dihedral = END_OPTS.angle;
const fmt = (kind: string, x: number) => x.toFixed(kind === 'distance' ? 3 : 1);

// GaussView's default: the smaller side moves as a group, the other end is fixed
function defaultEnds(core: EditorCore, kind: string, ids: number[]) {
  const a = ids[0], z = ids[ids.length - 1];
  const group = kind === 'distance' ? 'group' : 'rotgroup';
  let nA: number, nZ: number;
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

function editor(ctx: Ctx, ids: number[], { onClose, memo }: { onClose?: () => void; memo?: Map<string, any> } = {}): { el: HTMLElement; update?: (force?: boolean) => void; focus?: (ch?: string) => void } {
  const { core, ui, viewer } = ctx;
  const m = core.measure(ids);
  if (!m) return { el: h('div', { class: 'muted' }, 'Select 2, 3 or 4 atoms (in order) to edit a length, angle or dihedral.') };
  const kind = m.kind;
  const [lo, hi, step] = RANGE[kind];
  const name = (i: number) => core.mol.atoms[i].el + (i + 1);
  const label = ids.map(name).join('–');
  const num = h('input', { type: 'number', step, value: fmt(kind, m.value), class: 'geo-value', title: 'type a value, Enter applies, Esc reverts' });
  const slider = h('input', { type: 'range', min: lo, max: hi, step, value: m.value });

  // per-end displacement; remembered per measurement so a re-render (e.g. order change) keeps it
  const key = ids.join('-');
  const ends = memo?.get(key) ?? defaultEnds(core, kind, ids);
  memo?.set(key, ends);
  const endSel = (which: 'a' | 'b', atom: number) => {
    const s = h('select', { title: `how ${name(atom)} moves` },
      ...END_OPTS[kind].map(([val, text]) => h('option', { value: val, selected: ends[which] === val }, text)));
    s.onchange = () => { ends[which] = s.value; };
    return s;
  };
  const selA = endSel('a', ids[0]);
  const selZ = endSel('b', ids[ids.length - 1]);

  // one undo step per edit session; Esc undoes the session
  let open = false;
  const apply = (val: number) => {
    if (!Number.isFinite(val)) return;
    if (!open) { core.checkpoint(`set ${kind}`); open = true; }
    const mode = { ...ends };
    if (kind === 'distance') core.setDistance(ids[0], ids[1], val, mode);
    if (kind === 'angle') core.setAngle(ids[0], ids[1], ids[2], val, mode);
    if (kind === 'dihedral') core.setDihedral(ids[0], ids[1], ids[2], ids[3], val, mode);
  };
  const commit = () => { open = false; };
  const revert = () => { if (open) { core.undo(); open = false; } update(true); };
  let ordEl: HTMLInputElement | null = null; // bond-order field (distance editor only), kept in step with the length
  const update = (force = false) => {
    const now = core.measure(ids);
    if (!now) return;
    if (ordEl && document.activeElement !== ordEl) ordEl.value = String(core.order(ids[0], ids[1]));
    if (force || document.activeElement !== num) num.value = fmt(kind, now.value);
    slider.value = String(now.value);
  };

  num.addEventListener('keydown', (e) => {
    if (e.key === 'Enter') { e.preventDefault(); apply(parseFloat(num.value)); commit(); update(true); num.select(); ui.status(`${kind} ${label} = ${num.value} ${m.unit}`); }
    if (e.key === 'Escape') { e.preventDefault(); e.stopPropagation(); revert(); num.blur(); }
  });
  num.addEventListener('blur', () => { if (!open) update(true); });
  slider.oninput = () => { apply(parseFloat(slider.value)); num.value = fmt(kind, +slider.value); };
  slider.onchange = commit;

  const extra = [];
  if (kind === 'dihedral') {
    extra.push(row(btn('Newman', () => viewer.viewDown(core.pos(ids[1]), core.pos(ids[2])), `look down ${name(ids[1])}→${name(ids[2])}`),
      btn('Newman ⇄', () => viewer.viewDown(core.pos(ids[2]), core.pos(ids[1])), `look down ${name(ids[2])}→${name(ids[1])}`)));
  }
  if (kind === 'distance') {
    const [a, b] = ids;
    const ord = h('input', { type: 'number', step: 0.05, min: 0, max: 3, value: core.order(a, b), class: 'geo-order', title: 'Bond order (float). Order and length are coupled by one formula (UFF rest length with Pauling term; re-scaled below order 1 for half bonds): setting one moves the other.' });
    const setOrd = () => { core.setOrder(a, b, parseFloat(ord.value)); update(true); };
    ord.addEventListener('keydown', (e) => { if (e.key === 'Enter') { e.preventDefault(); setOrd(); } });
    ord.onchange = setOrd;
    ordEl = ord;
    extra.push(row(h('span', { class: 'muted' }, 'bond order'), ord, h('span', { class: 'muted' }, '↔ length')));
    const ea = core.mol.atoms[a].el, eb = core.mol.atoms[b].el;
    const n0 = core.order(a, b);
    if (n0 > 0 && n0 < 1 && !hasTsData(ea, eb)) {
      extra.push(row(h('span', { class: 'muted', title: 'This element pair is not in the 87-TS calibration: its partial-bond length is UFF with the half-bond Pauling factor fitted on other pairs. Treat it as a guess.' },
        `No TS length data for ${[ea, eb].sort().join('–')}: partial lengths are a guess.`)));
    }
  }

  const el = h('div', {},
    row(h('b', {}, `${kind} ${label}`), h('span', { class: 'muted' }, m.unit)),
    row(num, slider),
    row(h('label', { class: 'muted' }, name(ids[0]), selA), h('label', { class: 'muted' }, name(ids[ids.length - 1]), selZ)),
    ...extra,
    onClose ? row(btn('Close', onClose)) : null);
  return { el, update, focus: (ch?: string) => { num.focus(); num.value = ch ?? num.value; if (ch === undefined) num.select(); } };
}

export const mount: ToolMount = (ctx, body) => {
  const { core, ui } = ctx;
  let current: ReturnType<typeof editor> | null = null;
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
  ui.on('key', (e: KeyboardEvent) => {
    if (!current?.focus || !/^[0-9.\-]$/.test(e.key)) return;
    e.preventDefault();
    current.focus(e.key);
  });

  // GaussView Modify dialog
  ui.openModify = (ids: number[]) => {
    dialog({ title: 'Modify', body: [editor(ctx, ids).el], cancel: 'Close' });
  };
};
