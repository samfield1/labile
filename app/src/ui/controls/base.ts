// Shared mouse machinery. A control scheme maps (button, modifiers, what is under the cursor,
// current tool) to one of the reusable Actions below. Schemes are small; swapping them is the
// point (choose the intuitive one by trying them).
import type * as THREE from 'three';
import { v, elementInfo } from '../core';
import type { EditorCore, Vec3 } from '../core';
import type { Viewer, Hover } from '../viewer';
import type { Ctx } from '../types';
import { attachGroup, placeGroup } from '../groups';

const DRAG_PX = 4;

/** What a pointer-down records: where, which button, modifiers and what was under the cursor. */
export interface Start {
  ev: PointerEvent; x: number; y: number; button: number; hit: Hover | null;
  shift: boolean; ctrl: boolean; alt: boolean; dragging: boolean; lx?: number; ly?: number;
}
/** A drag in progress. begin/end are optional. */
export interface DragAction {
  begin?(s: Start): void;
  move(ev: PointerEvent, dx: number, dy: number): void;
  end?(ev: PointerEvent): void;
}

export class ControlScheme {
  static id = 'base';
  static label = 'base';
  static help = '';
  static tools: string[] = ['navigate']; // tool modes this scheme offers

  ctx: Ctx; // {core, viewer, ui}
  core: EditorCore;
  viewer: Viewer;
  tool: string;
  start: Start | null = null;
  action: DragAction | null = null;
  _hoverKey?: string;
  _ctx: (e: Event) => void;

  constructor(ctx: Ctx) {
    this.ctx = ctx;
    this.core = ctx.core;
    this.viewer = ctx.viewer;
    this.tool = (this.constructor as typeof ControlScheme).tools[0];
    this._down = this._down.bind(this);
    this._move = this._move.bind(this);
    this._up = this._up.bind(this);
    this._wheel = this._wheel.bind(this);
    this._ctx = (e: Event) => e.preventDefault();
    this._dbl = this._dbl.bind(this);
  }

  attach() {
    const c = this.viewer.canvas;
    c.addEventListener('pointerdown', this._down);
    c.addEventListener('pointermove', this._move);
    c.addEventListener('pointerup', this._up);
    c.addEventListener('wheel', this._wheel as EventListener, { passive: false });
    c.addEventListener('contextmenu', this._ctx);
    c.addEventListener('dblclick', this._dbl);
  }
  detach() {
    const c = this.viewer.canvas;
    c.removeEventListener('pointerdown', this._down);
    c.removeEventListener('pointermove', this._move);
    c.removeEventListener('pointerup', this._up);
    c.removeEventListener('wheel', this._wheel as EventListener);
    c.removeEventListener('contextmenu', this._ctx);
    c.removeEventListener('dblclick', this._dbl);
  }
  setTool(t: string) { this.tool = t; }

  // ---- override in schemes -------------------------------------------------------------
  // return an Action instance (or null) for a drag that started with `start`
  dragAction(_start: Start): DragAction | null { return new RotateAction(this); }
  // a click (no drag)
  click(_start: Start, _ev?: PointerEvent): any {}
  wheel(ev: WheelEvent, _hit?: Hover | null) { this.viewer.zoom(ev.deltaY > 0 ? 1.1 : 1 / 1.1); }
  dblclick(hit: Hover | null, ev: MouseEvent) { if (hit?.type === 'atom') this.core.select(this.core.fragmentOf(hit.index), { add: ev.shiftKey }); }

  // ---- dispatcher -------------------------------------------------------------------------
  _down(ev: PointerEvent) {
    this.viewer.canvas.setPointerCapture(ev.pointerId);
    const hit = this.viewer.pick(ev);
    this.start = { ev, x: ev.clientX, y: ev.clientY, button: ev.button, hit,
      shift: ev.shiftKey, ctrl: ev.ctrlKey || ev.metaKey, alt: ev.altKey, dragging: false };
    this.action = null;
  }
  _move(ev: PointerEvent) {
    if (!this.start) {
      const hit = this.viewer.pick(ev);
      const key = JSON.stringify(hit);
      if (key !== this._hoverKey) { this._hoverKey = key; this.viewer.hover = hit; this.viewer.rebuild(); }
      return;
    }
    const s = this.start;
    if (!s.dragging && Math.hypot(ev.clientX - s.x, ev.clientY - s.y) > DRAG_PX) {
      s.dragging = true;
      this.action = this.dragAction(s);
      this.action?.begin?.(s);
      s.lx = s.x; s.ly = s.y;
    }
    if (s.dragging && this.action) {
      this.action.move(ev, ev.clientX - s.lx!, ev.clientY - s.ly!);
      s.lx = ev.clientX; s.ly = ev.clientY;
    }
  }
  _up(ev: PointerEvent) {
    const s = this.start;
    this.start = null;
    if (!s) return;
    if (s.dragging) this.action?.end?.(ev);
    else this.click(s, ev);
    this.action = null;
  }
  _wheel(ev: WheelEvent) {
    ev.preventDefault();
    this.wheel(ev, this.viewer.pick(ev));
  }
  _dbl(ev: MouseEvent) { this.dblclick(this.viewer.pick(ev), ev); }

  // ---- shared click behaviours -------------------------------------------------------------
  selectClick(s: Start, { add = false }: { add?: boolean } = {}) {
    const hit = s.hit;
    if (!hit) { if (!s.shift && !s.ctrl) this.core.clearSelection(); return; }
    const ids = hit.type === 'atom' ? [hit.index] : [hit.i, hit.j];
    if (s.button === 2) { this.core.select(ids, { remove: true }); return; } // IQmol: right-click removes
    if (s.shift || s.ctrl) this.core.select(ids, { toggle: true });
    else this.core.select(ids, { add });
  }
  placeAtomClick(s: Start, ev: { clientX: number; clientY: number }) {
    const hit = s.hit;
    const el = this.core.element;
    if (this.core.group && hit?.type !== 'bond') {
      if (hit?.type === 'atom') attachGroup(this.ctx, hit.index);
      else placeGroup(this.ctx, this.viewer.worldAt(ev));
      return;
    }
    if (hit?.type === 'atom') {
      const a = this.core.mol.atoms[hit.index];
      if (a.el === 'H' && el !== 'H') {
        // replace hydrogen, Avogadro/GaussView style (fills the new atom's valence with H)
        this.core.replaceHydrogen(hit.index, el);
        this.ctx.ui?.status?.(`H → ${el}`);
      } else {
        const p = this.core.growPosition(hit.index, el);
        this.core.addAtom(el, p, { bondTo: hit.index });
      }
      return;
    }
    if (hit?.type === 'bond') {
      this.core.bumpOrder(hit.i, hit.j, 1);
      return;
    }
    const p = this.viewer.worldAt(ev);
    this.core.addAtom(el, p);
  }
}

// ---- Actions ----------------------------------------------------------------------------------

export class RotateAction implements DragAction {
  v: Viewer;
  constructor(sc: ControlScheme) { this.v = sc.viewer; }
  move(_ev: PointerEvent, dx: number, dy: number) { this.v.rotate(dx, dy); }
}
export class RollAction implements DragAction {
  v: Viewer;
  constructor(sc: ControlScheme) { this.v = sc.viewer; }
  move(_ev: PointerEvent, dx: number, _dy?: number) { this.v.roll(dx); }
}
export class PanAction implements DragAction {
  v: Viewer;
  constructor(sc: ControlScheme) { this.v = sc.viewer; }
  move(_ev: PointerEvent, dx: number, dy: number) { this.v.pan(dx, dy); }
}
// GaussView right-drag: horizontal rolls about the view axis, vertical zooms
export class ZoomRollAction implements DragAction {
  v: Viewer;
  constructor(sc: ControlScheme) { this.v = sc.viewer; }
  move(_ev: PointerEvent, dx: number, dy: number) { if (dx) this.v.roll(dx); if (dy) this.v.zoom(Math.exp(dy * 0.01)); }
}

// live value of a 2/3/4-atom measurement in the status line (Avogadro shows this while drawing)
export function reportMeasure(sc: ControlScheme, ids: number[], prefix = '') {
  const m = sc.core.measure(ids);
  if (!m) return;
  const lab = ids.map((i) => sc.core.mol.atoms[i].el + (i + 1)).join('–');
  sc.ctx.ui?.status?.(`${prefix}${m.kind} ${lab} = ${m.value.toFixed(m.kind === 'distance' ? 3 : 1)} ${m.unit}`);
}

// the two atoms of a bond the user means: a selected pair, or the bond under the cursor
export function pickedBond(core: EditorCore, hit: Hover | null): [number, number] {
  const sel = core.selectionOrdered();
  if (sel.length === 2 && core.order(sel[0], sel[1]) > 0) return [sel[0], sel[1]];
  if (hit?.type === 'bond') return [hit.i, hit.j];
  return null as unknown as [number, number]; // only called after the 'selbond' target matched
}

// a neighbour of x other than y, heavy atoms first (for reporting the dihedral across x-y)
function sideNeighbor(core: EditorCore, x: number, y: number): number | undefined {
  const nb = core.neighbors(x, 0.01).filter((k) => k !== y);
  nb.sort((p, q) => Number(core.mol.atoms[p].el === 'H') - Number(core.mol.atoms[q].el === 'H'));
  return nb[0];
}

// IQmol ctrl+left-drag on a selected bond: twist the smaller side about the bond axis
export class BondTwistAction implements DragAction {
  sc: ControlScheme; a: number; b: number;
  ring?: boolean; ids: number[] = []; na?: number; nb?: number;
  constructor(sc: ControlScheme, [a, b]: [number, number]) { this.sc = sc; this.a = a; this.b = b; }
  begin() {
    const core = this.sc.core;
    const gA = core.endGroup(this.a, this.b), gB = core.endGroup(this.b, this.a);
    if (core.fragmentOf(this.a, { cut: [this.a, this.b] }).includes(this.b)) {
      this.ring = true;
      this.sc.ctx.ui?.status?.('ring bond: cannot twist (use the dihedral editor)', 'warn');
      return;
    }
    this.ids = gB.length <= gA.length ? gB : gA;
    this.na = sideNeighbor(core, this.a, this.b);
    this.nb = sideNeighbor(core, this.b, this.a);
    core.checkpoint('twist bond');
  }
  move(_ev: PointerEvent, dx: number) {
    if (this.ring || !dx) return;
    const core = this.sc.core;
    const pa = core.pos(this.a);
    core.rotateAtoms(this.ids, pa, v.sub(core.pos(this.b), pa), dx * 0.01);
    if (this.na !== undefined && this.nb !== undefined) reportMeasure(this.sc, [this.na, this.a, this.b, this.nb], 'twist: ');
  }
}

// IQmol ctrl+right-drag on a selected bond: stretch it (smaller side moves)
export class BondStretchAction implements DragAction {
  sc: ControlScheme; a: number; b: number;
  constructor(sc: ControlScheme, [a, b]: [number, number]) { this.sc = sc; this.a = a; this.b = b; }
  begin() { this.sc.core.checkpoint('stretch bond'); }
  move(_ev: PointerEvent, dx: number, dy: number) {
    const core = this.sc.core;
    const d = v.norm(v.sub(core.pos(this.a), core.pos(this.b)));
    core.setDistance(this.a, this.b, Math.max(0.5, d + (dx - dy) * 0.005), 'auto');
    reportMeasure(this.sc, [this.a, this.b], 'stretch: ');
  }
}

export class ZoomAction implements DragAction {
  v: Viewer;
  constructor(sc: ControlScheme) { this.v = sc.viewer; }
  move(_ev: PointerEvent, _dx: number, dy: number) { this.v.zoom(Math.exp(dy * 0.01)); }
}

// left/right drag from an atom: change the bond order to the atom it ends on, or grow a new atom
export class BondDragAction implements DragAction {
  sc: ControlScheme; delta: number; grow: boolean;
  from = 0; core!: EditorCore; v!: Viewer;
  constructor(sc: ControlScheme, delta: number, { grow = true }: { grow?: boolean } = {}) {
    this.sc = sc; this.delta = delta; this.grow = grow;
  }
  begin(s: Start) { this.from = (s.hit as { index: number }).index; this.core = this.sc.core; this.v = this.sc.viewer; }
  move(ev: PointerEvent) {
    const a = this.core.pos(this.from);
    const hit = this.v.pick(ev);
    const b = hit?.type === 'atom' && hit.index !== this.from ? this.core.pos(hit.index) : this.v.worldAt(ev, a);
    this.v.showRubber(a, b);
    (this.v.rubber.material as THREE.LineDashedMaterial).color.set(this.delta > 0 ? 0xffffff : 0xff6666);
  }
  end(ev: PointerEvent) {
    this.v.hideRubber();
    const hit = this.v.pick(ev);
    if (hit?.type === 'atom' && hit.index !== this.from) {
      const o = this.core.bumpOrder(this.from, hit.index, this.delta);
      this.sc.ctx.ui?.status?.(`bond ${this.from + 1}–${hit.index + 1}: order ${o.toFixed(2)}`);
      return;
    }
    if (this.delta > 0 && this.grow && this.core.group) { attachGroup(this.sc.ctx, this.from); return; }
    if (this.delta > 0 && this.grow) {
      const el = this.core.element;
      const a = this.core.pos(this.from);
      let p = this.v.worldAt(ev, a);
      const d = v.sub(p, a);
      const bl = elementInfo(this.core.mol.atoms[this.from].el).r + elementInfo(el).r;
      p = v.add(a, v.scale(v.unit(d), bl));
      this.core.addAtom(el, p, { bondTo: this.from, order: 1 });
    }
  }
}

// translate atoms in the screen plane
export class MoveAtomsAction implements DragAction {
  sc: ControlScheme; ids: number[];
  constructor(sc: ControlScheme, ids: number[]) { this.sc = sc; this.ids = ids; }
  begin() { this.sc.core.checkpoint('move'); }
  move(_ev: PointerEvent, dx: number, dy: number) {
    const core = this.sc.core;
    const ref = core.centroid(this.ids);
    core.translateAtoms(this.ids, this.sc.viewer.screenDelta(dx, dy, ref));
  }
}

// trackball-rotate a set of atoms about their centroid (IQmol ctrl-drag)
export class RotateAtomsAction implements DragAction {
  sc: ControlScheme; ids: number[]; center: Vec3 | null;
  constructor(sc: ControlScheme, ids: number[], center: Vec3 | null = null) { this.sc = sc; this.ids = ids; this.center = center; }
  begin() { this.sc.core.checkpoint('rotate fragment'); }
  move(_ev: PointerEvent, dx: number, dy: number) {
    const core = this.sc.core;
    const c = this.center || core.centroid(this.ids);
    const { right, up } = this.sc.viewer.viewAxes();
    if (dx) core.rotateAtoms(this.ids, c, up, dx * 0.01);
    if (dy) core.rotateAtoms(this.ids, c, right, dy * 0.01);
  }
}

// rotate atoms about the view axis (in-plane spin)
export class SpinAtomsAction implements DragAction {
  sc: ControlScheme; ids: number[];
  constructor(sc: ControlScheme, ids: number[]) { this.sc = sc; this.ids = ids; }
  begin() { this.sc.core.checkpoint('spin fragment'); }
  move(_ev: PointerEvent, dx: number) {
    const core = this.sc.core;
    const { out } = this.sc.viewer.viewAxes();
    core.rotateAtoms(this.ids, core.centroid(this.ids), out, dx * 0.01);
  }
}

export class BoxSelectAction implements DragAction {
  sc: ControlScheme; add: boolean;
  x0 = 0; y0 = 0; r!: DOMRect; ev?: PointerEvent;
  constructor(sc: ControlScheme, add: boolean) { this.sc = sc; this.add = add; }
  begin(s: Start) { this.x0 = s.x; this.y0 = s.y; const r = this.sc.viewer.canvas.getBoundingClientRect(); this.r = r; }
  move(ev: PointerEvent) { this.sc.viewer.showBox(this.x0 - this.r.left, this.y0 - this.r.top, ev.clientX - this.r.left, ev.clientY - this.r.top); this.ev = ev; }
  end(ev: PointerEvent) {
    this.sc.viewer.hideBox();
    const ids = this.sc.viewer.atomsInRect(this.x0 - this.r.left, this.y0 - this.r.top, ev.clientX - this.r.left, ev.clientY - this.r.top);
    this.sc.core.select(ids, { add: this.add });
  }
}

// GaussView-style: drag vertically on a selected measurement to change it continuously
export class MeasureDragAction implements DragAction {
  sc: ControlScheme; ids: number[];
  constructor(sc: ControlScheme, ids: number[]) { this.sc = sc; this.ids = ids; }
  begin() { this.sc.core.checkpoint('measure drag'); }
  move(_ev: PointerEvent, _dx: number, dy: number) {
    const c = this.sc.core;
    const m = c.measure(this.ids);
    if (!m) return;
    const ids = this.ids;
    if (m.kind === 'distance') c.setDistance(ids[0], ids[1], Math.max(0.5, m.value - dy * 0.01));
    if (m.kind === 'angle') c.setAngle(ids[0], ids[1], ids[2], Math.min(179.9, Math.max(1, m.value - dy * 0.5)));
    if (m.kind === 'dihedral') c.setDihedral(ids[0], ids[1], ids[2], ids[3], m.value - dy * 0.8);
    reportMeasure(this.sc, ids);
  }
}

// selection or, if nothing selected, the fragment under the cursor
export function targetAtoms(core: EditorCore, hit: Hover | null): number[] {
  if (hit?.type === 'atom' && core.selection.has(hit.index)) return [...core.selection];
  if (hit?.type === 'atom') return core.fragmentOf(hit.index);
  if (hit?.type === 'bond') return core.fragmentOf(hit.i);
  return core.selection.size ? [...core.selection] : [];
}
