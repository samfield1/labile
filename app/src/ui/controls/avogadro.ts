// Avogadro 2-like scheme: explicit tools.
//   Navigate: left rotate · right pan · middle zoom · wheel zoom · ctrl+left roll
//   Draw: click space = atom · drag from atom = bonded atom or bond · click bond = cycle 1→2→3→1
//         right-click atom/bond = delete · wheel zoom
//   Manipulate: left-drag atom moves it (or the selection) · right-drag rotates selection
//   Measure: click up to 4 atoms · Select: click / box (shift adds)
import type { Start, DragAction } from './base';
import {
  ControlScheme, RotateAction, PanAction, ZoomAction, RollAction, BondDragAction,
  MoveAtomsAction, RotateAtomsAction, BoxSelectAction,
} from './base';

export class AvogadroScheme extends ControlScheme {
  static override id = 'avogadro';
  static override label = 'Avogadro';
  static override tools = ['navigate', 'draw', 'manipulate', 'measure', 'select'];
  static override help = `<b>Navigate</b>: left rotate, right pan, middle zoom ·
    <b>Draw</b>: click space = atom, drag atom = bond/atom, click bond cycles order, right-click deletes ·
    <b>Manipulate</b>: drag atom moves it, right-drag rotates selection · <b>Measure</b>: click ≤4 atoms ·
    <b>Select</b>: click/box`;

  override dragAction(s: Start): DragAction | null {
    const hit = s.hit;
    if (s.button === 1) return new ZoomAction(this);
    switch (this.tool) {
      case 'draw':
        if (s.button === 0 && hit?.type === 'atom') return new BondDragAction(this, +1);
        break;
      case 'manipulate':
        if (s.button === 0 && hit?.type === 'atom')
          return new MoveAtomsAction(this, this.core.selection.has(hit.index) ? [...this.core.selection] : [hit.index]);
        if (s.button === 2 && this.core.selection.size) return new RotateAtomsAction(this, [...this.core.selection]);
        break;
      case 'select':
        if (s.button === 0) return new BoxSelectAction(this, s.shift);
        break;
      default:
    }
    if (s.button === 2) return new PanAction(this);
    if (s.ctrl) return new RollAction(this);
    return new RotateAction(this);
  }

  override click(s: Start, ev?: PointerEvent) {
    const hit = s.hit;
    if (this.tool === 'draw') {
      if (s.button === 2) {
        if (hit?.type === 'atom') this.core.removeAtoms([hit.index]);
        if (hit?.type === 'bond') this.core.setOrder(hit.i, hit.j, 0);
        return;
      }
      if (hit?.type === 'bond') {
        const o = Math.round(this.core.order(hit.i, hit.j));
        this.core.setOrder(hit.i, hit.j, o >= 3 ? 1 : o + 1);
        return;
      }
      if (s.button === 0) return this.placeAtomClick(s, ev!);
      return;
    }
    if (s.button !== 0) return;
    if (this.tool === 'measure') {
      if (hit?.type !== 'atom') return this.core.clearSelection();
      if (this.core.selection.size >= 4) this.core.clearSelection();
      this.core.select([hit.index], { add: true });
      return;
    }
    this.selectClick(s);
  }
}
