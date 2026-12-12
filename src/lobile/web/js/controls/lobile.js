// lobile scheme (Samuel's spec): the start point of a drag decides what it does.
//   left-drag  atom→atom   bond order +1 (new bond = 1)        atom→empty  grow a new atom
//   right-drag atom→atom   bond order −0.5 (removed at 0)
//   left-drag  empty       rotate view       shift: box select
//   right-drag empty       pan               middle-drag: zoom
//   ctrl+left-drag atom    rotate that fragment (IQmol)       ctrl+right-drag atom  move fragment
//   alt+left-drag atom     move atom / selection              shift+left-drag on selection: scrub the measurement
//   wheel over a bond      order ±0.05 (shift ±0.25)          wheel elsewhere: zoom
//   click atom: select (shift/ctrl toggles)   click empty: place atom (Build) or clear (Select)
import {
  ControlScheme, RotateAction, PanAction, ZoomAction, BondDragAction, MoveAtomsAction,
  RotateAtomsAction, BoxSelectAction, MeasureDragAction, targetAtoms,
} from './base.js';

export class LobileScheme extends ControlScheme {
  static id = 'lobile';
  static label = 'lobile (drag = bond)';
  static tools = ['build', 'select'];
  static help = `<b>left-drag atom→atom</b> +1 order · <b>right-drag atom→atom</b> −0.5 ·
    <b>left-drag atom→space</b> grow atom · <b>left-drag space</b> rotate · <b>right-drag space</b> pan ·
    <b>wheel on bond</b> ±0.05 · <b>ctrl+drag atom</b> rotate fragment · <b>ctrl+right-drag</b> move fragment ·
    <b>alt+drag</b> move atom · <b>shift+drag space</b> box select · <b>shift+drag on selection</b> scrub measurement ·
    <b>click space</b> place atom (Build)`;

  dragAction(s) {
    const hit = s.hit;
    const onAtom = hit?.type === 'atom';
    if (s.button === 1) return new ZoomAction(this);
    if (s.button === 0) {
      if (s.ctrl && hit) return new RotateAtomsAction(this, targetAtoms(this.core, hit));
      if (s.alt && onAtom) return new MoveAtomsAction(this, this.core.selection.has(hit.index) ? [...this.core.selection] : [hit.index]);
      if (s.shift && onAtom && this.core.selection.has(hit.index) && this.core.selection.size >= 2)
        return new MeasureDragAction(this, this.core.selectionOrdered());
      if (s.shift) return new BoxSelectAction(this, true);
      if (onAtom) return new BondDragAction(this, +1);
      return new RotateAction(this);
    }
    if (s.button === 2) {
      if (s.ctrl && hit) return new MoveAtomsAction(this, targetAtoms(this.core, hit));
      if (onAtom) return new BondDragAction(this, -0.5, { grow: false });
      return new PanAction(this);
    }
    return null;
  }

  click(s, ev) {
    if (s.button !== 0) return;
    if (s.hit) return this.selectClick(s);
    if (this.tool === 'build' && !s.shift && !s.ctrl) return this.placeAtomClick(s, ev);
    this.selectClick(s);
  }

  wheel(ev, hit) {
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
