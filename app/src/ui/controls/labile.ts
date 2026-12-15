// labile scheme: IQmol's editor plus Samuel's partial-bond gestures, written as a binding table.
//
// Each row is [tool, button, modifiers, target, action, help]. The first row that matches the
// drag (or click) and whose action returns non-null wins. Edit the table, not the dispatcher.
//   tool       'build' | 'select' | '*'
//   button     0 left · 1 middle · 2 right
//   modifiers  '' (none) · 'shift' · 'ctrl' · 'alt' · 'ctrl+shift' … in that order · '*' any
//   target     'empty' · 'atom' · 'hatom' (an H) · 'bond' · 'hit' (atom or bond) · 'any'
//              'selatom'   an atom that is selected
//              'selection' a selected atom while 2–4 atoms are selected (a measurement)
//              'selbond'   exactly one bonded pair is selected and the drag starts on it
// The help text in the sidebar is generated from the help column, so it cannot drift.
import type { Hover } from '../viewer';
import type { Start, DragAction } from './base';
import {
  ControlScheme, RotateAction, PanAction, ZoomRollAction, BondDragAction, MoveAtomsAction,
  RotateAtomsAction, BoxSelectAction, MeasureDragAction, BondTwistAction, BondStretchAction,
  targetAtoms, pickedBond,
} from './base';

const L = 0, M = 1, R = 2;

const ownSel = (sc: ControlScheme, hit: Hover | null): number[] => (hit?.type === 'atom' && sc.core.selection.has(hit.index) ? [...sc.core.selection] : [(hit as { index: number }).index]);
const orNull = (ids: number[] | null) => (ids && ids.length ? ids : null);

type DragRow = [string, number, string, string, (sc: ControlScheme, s: Start, ev?: PointerEvent) => DragAction | null, string];
type ClickRow = [string, number, string, string, (sc: ControlScheme, s: Start, ev: PointerEvent) => any, string];
type Row = DragRow | ClickRow;

export const DRAG: DragRow[] = [
  ['*', M, '*', 'any', (sc) => new ZoomRollAction(sc), '↔ roll · ↕ zoom'],
  ['*', L, 'ctrl', 'selbond', (sc, s) => new BondTwistAction(sc, pickedBond(sc.core, s.hit)), 'twist about the selected bond'],
  ['*', R, 'ctrl', 'selbond', (sc, s) => new BondStretchAction(sc, pickedBond(sc.core, s.hit)), 'stretch the selected bond'],
  ['*', L, 'ctrl', 'any', (sc, s) => (orNull(targetAtoms(sc.core, s.hit)) ? new RotateAtomsAction(sc, targetAtoms(sc.core, s.hit)) : null), 'rotate selection / fragment'],
  ['*', R, 'ctrl', 'any', (sc, s) => (orNull(targetAtoms(sc.core, s.hit)) ? new MoveAtomsAction(sc, targetAtoms(sc.core, s.hit)) : null), 'move selection / fragment'],
  ['*', L, 'alt', 'atom', (sc, s) => new MoveAtomsAction(sc, ownSel(sc, s.hit)), 'move one atom (or the selection)'],
  ['*', L, 'shift', 'selection', (sc) => new MeasureDragAction(sc, sc.core.selectionOrdered()), 'scrub the selected length / angle / dihedral'],
  ['*', L, 'shift', 'any', (sc) => new RotateAction(sc), 'rotate view (works in Select mode too)'],
  ['select', L, '', 'any', (sc) => new BoxSelectAction(sc, true), 'box select (adds)'],
  ['build', L, '', 'atom', (sc) => new BondDragAction(sc, +1), 'atom→atom: bond order +1 · atom→space: grow atom'],
  ['build', R, '', 'atom', (sc) => new BondDragAction(sc, -0.5, { grow: false }), 'atom→atom: bond order −0.5'],
  ['*', L, '', 'any', (sc) => new RotateAction(sc), 'rotate view'],
  ['*', R, '', 'any', (sc) => new PanAction(sc), 'pan'],
];

export const CLICK: ClickRow[] = [
  ['select', R, '*', 'hit', (sc, s) => sc.selectClick(s), 'remove from selection'],
  ['select', L, '*', 'hit', (sc, s) => sc.selectClick(s, { add: true }), 'add to selection (shift/ctrl toggles)'],
  ['build', L, '', 'hatom', (sc, s, ev) => (sc.core.group || sc.core.element !== 'H' ? sc.placeAtomClick(s, ev) : null), 'replace it with the current element or group (+ its H)'],
  ['build', L, '*', 'hit', (sc, s) => sc.selectClick(s), 'select (shift/ctrl toggles)'],
  ['build', L, '', 'empty', (sc, s, ev) => sc.placeAtomClick(s, ev), 'place atom'],
  ['*', L, '*', 'empty', (sc, s) => sc.selectClick(s), 'clear selection (Build: with shift/ctrl held)'],
];

function modString(s: Start) {
  return [s.ctrl && 'ctrl', s.alt && 'alt', s.shift && 'shift'].filter(Boolean).join('+');
}

function targetMatches(want: string, sc: ControlScheme, s: Start) {
  const hit = s.hit;
  const core = sc.core;
  switch (want) {
    case 'any': return true;
    case 'empty': return !hit;
    case 'hit': return !!hit;
    case 'atom': return hit?.type === 'atom';
    case 'bond': return hit?.type === 'bond';
    case 'hatom': return hit?.type === 'atom' && core.mol.atoms[hit.index].el === 'H';
    case 'selatom': return hit?.type === 'atom' && core.selection.has(hit.index);
    case 'selection': {
      const n = core.selection.size;
      return hit?.type === 'atom' && core.selection.has(hit.index) && n >= 2 && n <= 4;
    }
    case 'selbond': {
      const sel = core.selectionOrdered();
      if (sel.length !== 2 || !(core.order(sel[0], sel[1]) > 0)) return false;
      if (hit?.type === 'atom') return sel.includes(hit.index);
      if (hit?.type === 'bond') return sel.includes(hit.i) && sel.includes(hit.j);
      return false;
    }
    default: return false;
  }
}

function dispatch(table: Row[], sc: ControlScheme, s: Start, ev?: PointerEvent): any {
  const mods = modString(s);
  for (const [tool, button, m, target, act] of table) {
    if (tool !== '*' && tool !== sc.tool) continue;
    if (button !== s.button) continue;
    if (m !== '*' && m !== mods) continue;
    if (!targetMatches(target, sc, s)) continue;
    const r = (act as (sc: ControlScheme, s: Start, ev?: PointerEvent) => any)(sc, s, ev);
    if (r !== null) return r ?? true;
  }
  return null;
}

const BTN = ['left', 'middle', 'right'];
const TARGET: Record<string, string> = { any: '', empty: ' space', atom: ' atom', hatom: ' H', bond: ' bond', hit: ' atom/bond', selatom: ' selected atom', selection: ' on selection', selbond: ' selected bond' };
function helpFor(tool: string) {
  const line = (kind: string) => ([t, b, m, target, , text]: Row) => {
    if (t !== '*' && t !== tool) return null;
    const mod = m && m !== '*' ? `${m}+` : '';
    return `<b>${mod}${BTN[b]}-${kind}${TARGET[target]}</b> ${text}`;
  };
  return [...DRAG.map(line('drag')), ...CLICK.map(line('click'))].filter(Boolean).join(' · ')
    + ' · <b>wheel</b> zoom · <b>wheel on bond</b> order ±0.05 (shift ±0.25)';
}

export class LabileScheme extends ControlScheme {
  static override id = 'labile';
  static override label = 'labile (IQmol + partial bonds)';
  static override tools = ['build', 'select'];
  static override get help() { return helpFor('build'); }

  get help() { return helpFor(this.tool); }

  override dragAction(s: Start): DragAction | null {
    const a = dispatch(DRAG, this, s);
    return a === true ? null : a;
  }

  override click(s: Start, ev?: PointerEvent) { dispatch(CLICK, this, s, ev); }

  override wheel(ev: WheelEvent, hit?: Hover | null) {
    if (hit?.type === 'bond') {
      const step = (ev.shiftKey ? 0.25 : 0.05) * (ev.deltaY < 0 ? 1 : -1);
      const o = this.core.order(hit.i, hit.j);
      this.core.setOrder(hit.i, hit.j, Math.round((o + step) * 100) / 100);
      this.ctx.ui?.status?.(`bond ${hit.i + 1}–${hit.j + 1}: order ${this.core.order(hit.i, hit.j).toFixed(2)}`);
      return;
    }
    super.wheel(ev, hit);
  }
}
