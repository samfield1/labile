// GaussView-like scheme.
//   left-drag rotate · middle-drag or shift+left translate · right-drag zoom · ctrl+left roll
//   alt+left-drag rotate the fragment under the cursor · alt+shift+left translate it
// Tools follow GaussView's toolbar: Builder (click space: place element/fragment; click H:
// replace it), Inquire (pick up to 4 atoms to measure), Modify Bond/Angle/Dihedral (pick 2/3/4
// atoms, a dialog opens with value + slider + which side moves), Delete.
import type { Start, DragAction } from './base';
import {
  ControlScheme, RotateAction, PanAction, ZoomAction, RollAction, RotateAtomsAction,
  MoveAtomsAction, targetAtoms,
} from './base';

const NEED: Record<string, number> = { modifyBond: 2, modifyAngle: 3, modifyDihedral: 4 };

export class GaussViewScheme extends ControlScheme {
  static override id = 'gaussview';
  static override label = 'GaussView';
  static override tools = ['builder', 'inquire', 'modifyBond', 'modifyAngle', 'modifyDihedral', 'delete'];
  static override help = `<b>left</b> rotate · <b>middle / shift+left</b> translate · <b>right</b> zoom ·
    <b>ctrl+left</b> roll · <b>alt+left</b> rotate fragment · <b>alt+shift+left</b> move fragment ·
    tools: Builder, Inquire, Modify Bond/Angle/Dihedral (pick atoms, dialog opens), Delete`;

  override setTool(t: string) { super.setTool(t); this.core.clearSelection(); }

  override dragAction(s: Start): DragAction | null {
    if (s.alt && s.hit) return s.shift ? new MoveAtomsAction(this, targetAtoms(this.core, s.hit))
      : new RotateAtomsAction(this, targetAtoms(this.core, s.hit));
    if (s.button === 1 || (s.button === 0 && s.shift)) return new PanAction(this);
    if (s.button === 2) return new ZoomAction(this);
    if (s.button === 0 && s.ctrl) return new RollAction(this);
    return new RotateAction(this);
  }

  override click(s: Start, ev?: PointerEvent) {
    if (s.button !== 0) return;
    const hit = s.hit;
    if (this.tool === 'builder') return this.placeAtomClick(s, ev!);
    if (this.tool === 'delete') {
      if (hit?.type === 'atom') this.core.removeAtoms([hit.index]);
      if (hit?.type === 'bond') this.core.setOrder(hit.i, hit.j, 0);
      return;
    }
    if (hit?.type !== 'atom') { this.core.clearSelection(); return; }
    const need = NEED[this.tool] || 4;
    if (this.core.selection.size >= need) this.core.clearSelection();
    this.core.select([hit.index], { add: true });
    if (NEED[this.tool] && this.core.selection.size === need) {
      this.ctx.ui?.openModify?.(this.core.selectionOrdered());
    }
  }
}
