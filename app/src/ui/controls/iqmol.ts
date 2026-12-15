// IQmol-like scheme.
//   left-drag rotate · right-drag translate · wheel zoom · shift+left-drag box select
//   ctrl+left-drag rotate the selection (or fragment under cursor) about its centroid
//   ctrl+right-drag translate the selection · ctrl+shift+left spin about the view axis
//   Build tool: click space places the current element; click an atom adds a bonded atom
//   (click H replaces it); drag atom→atom makes a bond (+1).
import type { Start, DragAction } from './base';
import {
  ControlScheme, RotateAction, PanAction, BoxSelectAction, RotateAtomsAction, MoveAtomsAction,
  SpinAtomsAction, BondDragAction, targetAtoms,
} from './base';

export class IQmolScheme extends ControlScheme {
  static override id = 'iqmol';
  static override label = 'IQmol';
  static override tools = ['build', 'select', 'manipulate'];
  static override help = `<b>left</b> rotate · <b>right</b> translate · <b>wheel</b> zoom · <b>shift+left</b> box select ·
    <b>ctrl+left</b> rotate selection/fragment · <b>ctrl+right</b> move selection · <b>ctrl+shift+left</b> spin ·
    Build: click space = atom, click atom = grow/replace H, drag atom→atom = bond`;

  override dragAction(s: Start): DragAction | null {
    const hit = s.hit;
    if (s.ctrl) {
      const ids = targetAtoms(this.core, hit);
      if (!ids.length) return null;
      if (s.button === 2) return new MoveAtomsAction(this, ids);
      return s.shift ? new SpinAtomsAction(this, ids) : new RotateAtomsAction(this, ids);
    }
    if (s.button === 0 && s.shift) return new BoxSelectAction(this, true);
    if (s.button === 0 && this.tool === 'build' && hit?.type === 'atom') return new BondDragAction(this, +1);
    if (s.button === 0 && this.tool === 'manipulate' && hit?.type === 'atom') return new MoveAtomsAction(this, targetAtoms(this.core, hit));
    if (s.button === 2 || s.button === 1) return new PanAction(this);
    return new RotateAction(this);
  }

  override click(s: Start, ev?: PointerEvent) {
    if (s.button !== 0) return;
    if (this.tool === 'build' && !s.shift && !s.ctrl) return this.placeAtomClick(s, ev!);
    this.selectClick(s);
  }
}
