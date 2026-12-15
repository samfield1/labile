// EditorCore: the molecule, selection, undo/redo, geometry operations.
// Bond orders are floats everywhere (labile commitment 1).

export type Vec3 = [number, number, number];
export interface ElementInfo { z: number; color: number; r: number; vdw: number }
/** Bond order is a float (labile commitment 1); there is no integer bond type. */
export interface Atom { el: string; x: number; y: number; z: number }
export interface Bond { i: number; j: number; order: number }
export interface Molecule { atoms: Atom[]; bonds: Bond[]; charge: number; mult: number; title: string }
export interface Restraint { kind: string; atoms: number[]; target?: number; k?: number; source?: string; [key: string]: any }
export interface Fragment { molecule: { atoms: Atom[]; bonds: Bond[]; charge?: number }; dummy: number; anchor: number }
export type EndSpec = string;
export type EndMode = string | { a?: string; b?: string };
export interface EnergyInfo { hartree: number; method: string; [key: string]: any }
export interface Group { name: string; smiles: string; [key: string]: any }

export const ELEMENTS: Record<string, ElementInfo> = {
  H: { z: 1, color: 0xffffff, r: 0.32, vdw: 1.2 },
  He: { z: 2, color: 0xd9ffff, r: 0.46, vdw: 1.4 },
  Li: { z: 3, color: 0xcc80ff, r: 1.33, vdw: 1.82 },
  Be: { z: 4, color: 0xc2ff00, r: 1.02, vdw: 1.53 },
  B: { z: 5, color: 0xffb5b5, r: 0.85, vdw: 1.92 },
  C: { z: 6, color: 0x909090, r: 0.75, vdw: 1.7 },
  N: { z: 7, color: 0x3050f8, r: 0.71, vdw: 1.55 },
  O: { z: 8, color: 0xff0d0d, r: 0.63, vdw: 1.52 },
  F: { z: 9, color: 0x90e050, r: 0.64, vdw: 1.47 },
  Ne: { z: 10, color: 0xb3e3f5, r: 0.67, vdw: 1.54 },
  Na: { z: 11, color: 0xab5cf2, r: 1.55, vdw: 2.27 },
  Mg: { z: 12, color: 0x8aff00, r: 1.39, vdw: 1.73 },
  Al: { z: 13, color: 0xbfa6a6, r: 1.26, vdw: 1.84 },
  Si: { z: 14, color: 0xf0c8a0, r: 1.16, vdw: 2.1 },
  P: { z: 15, color: 0xff8000, r: 1.11, vdw: 1.8 },
  S: { z: 16, color: 0xffff30, r: 1.03, vdw: 1.8 },
  Cl: { z: 17, color: 0x1ff01f, r: 0.99, vdw: 1.75 },
  Ar: { z: 18, color: 0x80d1e3, r: 0.96, vdw: 1.88 },
  K: { z: 19, color: 0x8f40d4, r: 1.96, vdw: 2.75 },
  Ca: { z: 20, color: 0x3dff00, r: 1.71, vdw: 2.31 },
  Ti: { z: 22, color: 0xbfc2c7, r: 1.36, vdw: 2.0 },
  Cr: { z: 24, color: 0x8a99c7, r: 1.22, vdw: 2.0 },
  Mn: { z: 25, color: 0x9c7ac7, r: 1.19, vdw: 2.0 },
  Fe: { z: 26, color: 0xe06633, r: 1.16, vdw: 2.0 },
  Co: { z: 27, color: 0xf090a0, r: 1.11, vdw: 2.0 },
  Ni: { z: 28, color: 0x50d050, r: 1.1, vdw: 1.63 },
  Cu: { z: 29, color: 0xc88033, r: 1.12, vdw: 1.4 },
  Zn: { z: 30, color: 0x7d80b0, r: 1.18, vdw: 1.39 },
  Ga: { z: 31, color: 0xc28f8f, r: 1.24, vdw: 1.87 },
  Ge: { z: 32, color: 0x668f8f, r: 1.21, vdw: 2.11 },
  As: { z: 33, color: 0xbd80e3, r: 1.21, vdw: 1.85 },
  Se: { z: 34, color: 0xffa100, r: 1.16, vdw: 1.9 },
  Br: { z: 35, color: 0xa62929, r: 1.14, vdw: 1.85 },
  Kr: { z: 36, color: 0x5cb8d1, r: 1.17, vdw: 2.02 },
  Rb: { z: 37, color: 0x702eb0, r: 2.1, vdw: 3.03 },
  Sr: { z: 38, color: 0x00ff00, r: 1.85, vdw: 2.49 },
  Zr: { z: 40, color: 0x94e0e0, r: 1.54, vdw: 2.0 },
  Mo: { z: 42, color: 0x54b5b5, r: 1.38, vdw: 2.0 },
  Ru: { z: 44, color: 0x248f8f, r: 1.25, vdw: 2.0 },
  Rh: { z: 45, color: 0x0a7d8c, r: 1.25, vdw: 2.0 },
  Pd: { z: 46, color: 0x006985, r: 1.2, vdw: 1.63 },
  Ag: { z: 47, color: 0xc0c0c0, r: 1.28, vdw: 1.72 },
  Cd: { z: 48, color: 0xffd98f, r: 1.36, vdw: 1.58 },
  In: { z: 49, color: 0xa67573, r: 1.42, vdw: 1.93 },
  Sn: { z: 50, color: 0x668080, r: 1.4, vdw: 2.17 },
  Sb: { z: 51, color: 0x9e63b5, r: 1.4, vdw: 2.06 },
  Te: { z: 52, color: 0xd47a00, r: 1.36, vdw: 2.06 },
  I: { z: 53, color: 0x940094, r: 1.33, vdw: 1.98 },
  Xe: { z: 54, color: 0x429eb0, r: 1.31, vdw: 2.16 },
  Cs: { z: 55, color: 0x57178f, r: 2.32, vdw: 3.43 },
  Ir: { z: 77, color: 0x175487, r: 1.22, vdw: 2.0 },
  Pt: { z: 78, color: 0xd0d0e0, r: 1.23, vdw: 1.75 },
  Au: { z: 79, color: 0xffd123, r: 1.24, vdw: 1.66 },
  Hg: { z: 80, color: 0xb8b8d0, r: 1.33, vdw: 1.55 },
};

export const elementInfo = (el: string): ElementInfo => ELEMENTS[el] || { z: 0, color: 0xff1493, r: 1.0, vdw: 2.0 };

// typical valence for auto-geometry when growing atoms
export const VALENCE: Record<string, number> = { H: 1, C: 4, N: 3, O: 2, F: 1, Cl: 1, Br: 1, I: 1, S: 2, P: 3, B: 3, Si: 4 };

// ---- vector helpers (plain arrays) -------------------------------------------------
export const v = {
  sub: (a: Vec3, b: Vec3): Vec3 => [a[0] - b[0], a[1] - b[1], a[2] - b[2]],
  add: (a: Vec3, b: Vec3): Vec3 => [a[0] + b[0], a[1] + b[1], a[2] + b[2]],
  scale: (a: Vec3, s: number): Vec3 => [a[0] * s, a[1] * s, a[2] * s],
  dot: (a: Vec3, b: Vec3): number => a[0] * b[0] + a[1] * b[1] + a[2] * b[2],
  cross: (a: Vec3, b: Vec3): Vec3 => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]],
  norm: (a: Vec3): number => Math.hypot(a[0], a[1], a[2]),
  unit: (a: Vec3): Vec3 => { const n = Math.hypot(a[0], a[1], a[2]) || 1; return [a[0] / n, a[1] / n, a[2] / n]; },
};

// Rodrigues rotation of point p about axis (unit) through center by angle (rad)
export function rotatePoint(p: Vec3, center: Vec3, axis: Vec3, angle: number): Vec3 {
  const k = v.unit(axis);
  const r = v.sub(p, center);
  const c = Math.cos(angle), s = Math.sin(angle);
  const kxr = v.cross(k, r);
  const kdr = v.dot(k, r);
  return v.add(center, [
    r[0] * c + kxr[0] * s + k[0] * kdr * (1 - c),
    r[1] * c + kxr[1] * s + k[1] * kdr * (1 - c),
    r[2] * c + kxr[2] * s + k[2] * kdr * (1 - c),
  ]);
}

export function distance(a: Vec3, b: Vec3): number { return v.norm(v.sub(a, b)); }

// ---- Pauling bond order <-> length ------------------------------------------------------
// r(n) = r1 - c*ln(n). Mirrors labile.tsclean.pauling_distance (server is authoritative):
// c = 0.3 for orders >= PARTIAL_HI (Pauling 1947), pooled c = 0.5 for partial bonds, and the
// fitted per-pair (r1, c) of tsclean.PAIR_PARAMS for partial C-N, N-N, H-N.
// Bond order and bond length are one quantity in the editor: changing either moves the other.
export const PARTIAL_HI = 0.85;
export const MAX_ORDER = 3; // quadruple bonds are metal-metal only (Re2Cl8 2-); nothing here needs them
export const PAULING = { c: 0.5 };
const PAIR: Record<string, number[]> = { 'C-N': [1.46, 0.51], 'N-N': [1.42, 0.76], 'H-N': [1.03, 0.31] };
function paulingParams(elA: string, elB: string, partial: boolean): number[] {
  const r1 = elementInfo(elA).r + elementInfo(elB).r;
  if (!partial) return [r1, 0.3];
  return PAIR[[elA, elB].sort().join('-')] || [r1, PAULING.c];
}
export function paulingDistance(elA: string, elB: string, order: number): number {
  const [r1, c] = paulingParams(elA, elB, order < PARTIAL_HI);
  return r1 - c * Math.log(Math.max(order, 1e-3));
}
// Inverse of paulingDistance on the same branches. Lengths falling in the small gap between
// the two branches clamp to PARTIAL_HI.
export function paulingOrder(elA: string, elB: string, d: number): number {
  const [r1, c] = paulingParams(elA, elB, false);
  const n = Math.exp((r1 - d) / c);
  if (n >= PARTIAL_HI) return n;
  const [r1p, cp] = paulingParams(elA, elB, true);
  return Math.min(Math.exp((r1p - d) / cp), PARTIAL_HI);
}
// Order shown after a length edit. A length within INTEGER_SNAP of the Pauling length for 1, 2
// or 3 reads as that integer: real single bonds (sp3 C-C 1.54) sit ~0.04 A off the radii sum, and
// nudging one should not turn it partial. Otherwise 0.01 resolution, clamped to [0.05, 3].
export const INTEGER_SNAP = 0.06; // A; half the C=C / C#C Pauling gap, so integer windows never overlap
export function orderFromLength(elA: string, elB: string, d: number): number {
  for (const k of [1, 2, 3]) if (Math.abs(d - paulingDistance(elA, elB, k)) < INTEGER_SNAP) return k;
  const n = paulingOrder(elA, elB, d);
  return Math.min(3, Math.max(0.05, Math.round(n * 100) / 100));
}
export function angle(a: Vec3, b: Vec3, c: Vec3): number {
  const u = v.unit(v.sub(a, b)), w = v.unit(v.sub(c, b));
  return Math.acos(Math.max(-1, Math.min(1, v.dot(u, w)))) * 180 / Math.PI;
}
export function dihedral(a: Vec3, b: Vec3, c: Vec3, d: Vec3): number {
  const b0 = v.sub(a, b), b1 = v.unit(v.sub(c, b)), b2 = v.sub(d, c);
  const vv = v.sub(b0, v.scale(b1, v.dot(b0, b1)));
  const w = v.sub(b2, v.scale(b1, v.dot(b2, b1)));
  const x = v.dot(vv, w);
  const y = v.dot(v.cross(b1, vv), w);
  return Math.atan2(y, x) * 180 / Math.PI;
}

class Emitter {
  _h: Record<string, Array<(...a: any[]) => void>> = {};
  on(ev: string, fn: (...a: any[]) => void) { (this._h[ev] ||= []).push(fn); return () => this.off(ev, fn); }
  off(ev: string, fn: (...a: any[]) => void) { this._h[ev] = (this._h[ev] || []).filter((f) => f !== fn); }
  emit(ev: string, ...a: any[]) { for (const f of this._h[ev] || []) f(...a); }
}

export class EditorCore extends Emitter {
  mol: Molecule = { atoms: [], bonds: [], charge: 0, mult: 1, title: '' };
  selection: Set<number> = new Set();
  group: Group | null = null; // current substituent group tool {name, smiles}, or null when drawing elements
  restraints: Restraint[] = []; // {kind, atoms, target, k, source}
  undoStack: Array<{ s: string; label: string }> = [];
  redoStack: Array<{ s: string; label: string }> = [];
  element = 'C';
  method = 'GFN1-xTB';
  solvent: string | null = null;
  energy: EnergyInfo | null = null; // {hartree, method}
  _selOrder: number[] = [];
  streaming?: boolean; // set by the compute tool while a job streams frames

  // ---- snapshots / undo -------------------------------------------------------------
  snapshot() {
    return JSON.stringify({ mol: this.mol, restraints: this.restraints });
  }
  restore(s: string) {
    const d = JSON.parse(s);
    this.mol = d.mol; this.restraints = d.restraints;
    this.selection = new Set([...this.selection].filter((i) => i < this.mol.atoms.length));
    this.emit('change', { topology: true });
  }
  checkpoint(label = '') {
    this.undoStack.push({ s: this.snapshot(), label });
    if (this.undoStack.length > 200) this.undoStack.shift();
    this.redoStack = [];
  }
  undo() {
    const e = this.undoStack.pop();
    if (!e) return;
    this.redoStack.push({ s: this.snapshot(), label: e.label });
    this.restore(e.s);
  }
  redo() {
    const e = this.redoStack.pop();
    if (!e) return;
    this.undoStack.push({ s: this.snapshot(), label: e.label });
    this.restore(e.s);
  }

  // ---- loading ------------------------------------------------------------------------
  setMolecule(m: { atoms: Atom[]; bonds: Bond[]; charge?: number; mult?: number; title?: string; [k: string]: any }, { keepUndo = true, label = 'load' } = {}) {
    if (keepUndo) this.checkpoint(label);
    this.mol = {
      atoms: m.atoms.map((a) => ({ el: a.el, x: a.x, y: a.y, z: a.z })),
      bonds: m.bonds.map((b) => ({ i: b.i, j: b.j, order: b.order })),
      charge: m.charge ?? 0,
      mult: m.mult ?? 1,
      title: m.title || '',
    };
    this.selection.clear();
    this.emit('change', { topology: true, load: true });
  }
  toJSON() { return JSON.parse(JSON.stringify(this.mol)); }

  // ---- geometry accessors ----------------------------------------------------------
  pos(i: number): Vec3 { const a = this.mol.atoms[i]; return [a.x, a.y, a.z]; }
  setPos(i: number, p: Vec3) { const a = this.mol.atoms[i]; a.x = p[0]; a.y = p[1]; a.z = p[2]; }
  coords(): Vec3[] { return this.mol.atoms.map((a) => [a.x, a.y, a.z]); }
  setCoords(c: Vec3[], { emit = true } = {}) {
    c.forEach((p, i) => this.setPos(i, p));
    if (emit) this.emit('change', { geometry: true });
  }
  centroid(idx?: number[] | null): Vec3 {
    const ids = idx ?? this.mol.atoms.map((_, i) => i);
    if (!ids.length) return [0, 0, 0];
    const s: Vec3 = [0, 0, 0];
    for (const i of ids) { const p = this.pos(i); s[0] += p[0]; s[1] += p[1]; s[2] += p[2]; }
    return v.scale(s, 1 / ids.length);
  }

  // ---- bonds --------------------------------------------------------------------------
  bondIndex(i: number, j: number) {
    return this.mol.bonds.findIndex((b) => (b.i === i && b.j === j) || (b.i === j && b.j === i));
  }
  order(i: number, j: number) { const k = this.bondIndex(i, j); return k < 0 ? 0 : this.mol.bonds[k].order; }
  // Setting an order snaps the bond to its Pauling length (snap: false only for internal use,
  // e.g. when the order is being derived from a length the user just set).
  setOrder(i: number, j: number, order: number, { checkpoint = true, snap = true } = {}) {
    if (i === j) return;
    if (checkpoint) this.checkpoint('bond order');
    order = Math.round(Math.max(0, Math.min(MAX_ORDER, order)) * 1000) / 1000;
    const k = this.bondIndex(i, j);
    if (order <= 0.001) { if (k >= 0) this.mol.bonds.splice(k, 1); }
    else if (k >= 0) this.mol.bonds[k].order = order;
    else this.mol.bonds.push({ i: Math.min(i, j), j: Math.max(i, j), order });
    this.emit('change', { topology: true, bond: [i, j] });
    if (snap && order > 0.001) {
      const d = paulingDistance(this.mol.atoms[i].el, this.mol.atoms[j].el, order);
      this.setDistance(i, j, d, 'auto', { reorder: false });
    }
  }
  bumpOrder(i: number, j: number, delta: number) {
    // new bond via +delta starts at max(delta, 1) when delta >= 1; otherwise plain addition
    const o = this.order(i, j);
    const n = o === 0 && delta >= 1 ? 1 : o + delta;
    this.setOrder(i, j, n);
    return this.order(i, j);
  }
  neighbors(i: number, minOrder = 0.5): number[] {
    const out: number[] = [];
    for (const b of this.mol.bonds) {
      if (b.order < minOrder) continue;
      if (b.i === i) out.push(b.j); else if (b.j === i) out.push(b.i);
    }
    return out;
  }

  // ---- atoms --------------------------------------------------------------------------
  addAtom(el: string, p: Vec3, { bondTo = null, order = 1, checkpoint = true }: { bondTo?: number | null; order?: number; checkpoint?: boolean } = {}) {
    if (checkpoint) this.checkpoint('add atom');
    this.mol.atoms.push({ el, x: p[0], y: p[1], z: p[2] });
    const i = this.mol.atoms.length - 1;
    if (bondTo !== null && bondTo !== undefined) this.mol.bonds.push({ i: bondTo, j: i, order });
    this.emit('change', { topology: true });
    return i;
  }
  // GaussView/Avogadro-style: clicking an H with another element selected replaces it with that
  // element at a proper bond length and fills the new atom's valence with H (one undo step).
  replaceHydrogen(i: number, el: string) {
    const parent = this.neighbors(i, 0.01)[0];
    this.checkpoint(`H → ${el}`);
    this.mol.atoms[i].el = el;
    if (parent !== undefined) {
      const pp = this.pos(parent);
      const bl = elementInfo(this.mol.atoms[parent].el).r + elementInfo(el).r;
      this.setPos(i, v.add(pp, v.scale(v.unit(v.sub(this.pos(i), pp)), bl)));
    }
    const have = this.mol.bonds.filter((b) => b.i === i || b.j === i).reduce((t, b) => t + b.order, 0);
    const need = Math.max(0, Math.round((VALENCE[el] ?? 0) - have));
    for (let k = 0; k < need; k++) this.addAtom('H', this.growPosition(i, 'H'), { bondTo: i, checkpoint: false });
    this.emit('change', { topology: true });
    return i;
  }
  setElement(i: number, el: string) {
    this.checkpoint('element');
    this.mol.atoms[i].el = el;
    this.emit('change', { topology: true });
  }
  removeAtoms(ids: number[]) {
    if (!ids.length) return;
    this.checkpoint('delete');
    const del = new Set(ids);
    const map = new Map<number, number>();
    const atoms: Atom[] = [];
    this.mol.atoms.forEach((a, i) => { if (!del.has(i)) { map.set(i, atoms.length); atoms.push(a); } });
    this.mol.bonds = this.mol.bonds
      .filter((b) => !del.has(b.i) && !del.has(b.j))
      .map((b) => ({ i: map.get(b.i)!, j: map.get(b.j)!, order: b.order }));
    this.restraints = this.restraints
      .filter((r) => r.atoms.every((a) => !del.has(a)))
      .map((r) => ({ ...r, atoms: r.atoms.map((a) => map.get(a)!) }));
    this.mol.atoms = atoms;
    this.selection = new Set([...this.selection].filter((i) => !del.has(i)).map((i) => map.get(i)!));
    this.emit('change', { topology: true });
  }

  // where to put a new atom grown from atom i
  growPosition(i: number, el = 'C'): Vec3 {
    const p = this.pos(i);
    const nb = this.neighbors(i, 0.5);
    const bl = elementInfo(this.mol.atoms[i].el).r + elementInfo(el).r;
    if (!nb.length) return v.add(p, [bl, 0, 0]);
    const vs = nb.map((j) => v.unit(v.sub(this.pos(j), p)));
    let dir: Vec3;
    if (nb.length === 1) {
      // 120 deg from the existing bond, in the plane of the neighbour's neighbour if any
      const j = nb[0];
      const nn = this.neighbors(j, 0.5).filter((k) => k !== i);
      let perp: Vec3;
      if (nn.length) {
        const ref = v.sub(this.pos(nn[0]), this.pos(j));
        perp = v.unit(v.sub(ref, v.scale(vs[0], v.dot(ref, vs[0]))));
        perp = v.scale(perp, -1); // zig-zag
      } else {
        perp = v.unit(v.cross(vs[0], Math.abs(vs[0][0]) < 0.9 ? [1, 0, 0] : [0, 1, 0]));
      }
      dir = v.add(v.scale(vs[0], -0.5), v.scale(perp, Math.sqrt(3) / 2));
    } else {
      const s = vs.reduce((a, b) => v.add(a, b), [0, 0, 0]);
      if (v.norm(s) < 0.3) dir = v.unit(v.cross(vs[0], vs[1]));
      else dir = v.scale(v.unit(s), -1);
      if (nb.length === 2 && v.norm(s) > 0.3) {
        // tetrahedral-ish: tilt out of plane
        const n = v.unit(v.cross(vs[0], vs[1]));
        dir = v.unit(v.add(v.scale(v.unit(s), -0.58), v.scale(n, 0.82)));
        // pick the free side
        const occupied = this.neighbors(i, 0.0).map((j) => v.unit(v.sub(this.pos(j), p)));
        if (occupied.some((o) => v.dot(o, dir) > 0.8)) dir = v.unit(v.add(v.scale(v.unit(s), -0.58), v.scale(n, -0.82)));
      }
    }
    return v.add(p, v.scale(v.unit(dir), bl));
  }

  // replace hydrogen hIdx (or grow from heavy atom) with a fragment {molecule, dummy, anchor}
  attachFragment(target: number, frag: Fragment) {
    const fm = frag.molecule;
    const P = (a: Atom): Vec3 => [a.x, a.y, a.z];
    let parent: number, hpos: Vec3, removeH: number | null = null;
    if (this.mol.atoms[target].el === 'H') {
      parent = this.neighbors(target, 0.5)[0];
      if (parent === undefined) return;
      hpos = this.pos(target);
      removeH = target;
    } else {
      parent = target;
      hpos = this.growPosition(target, fm.atoms[frag.anchor].el);
    }
    this.checkpoint('attach fragment');
    const pp = this.pos(parent);
    const u = v.unit(v.sub(P(fm.atoms[frag.dummy]), P(fm.atoms[frag.anchor])));
    const t = v.unit(v.sub(pp, hpos));
    let axis = v.cross(u, t);
    let ang = Math.acos(Math.max(-1, Math.min(1, v.dot(u, t))));
    if (v.norm(axis) < 1e-6) axis = Math.abs(u[0]) < 0.9 ? v.cross(u, [1, 0, 0]) : v.cross(u, [0, 1, 0]);
    const bl = elementInfo(this.mol.atoms[parent].el).r + elementInfo(fm.atoms[frag.anchor].el).r;
    const anchorPos = v.add(pp, v.scale(v.unit(v.sub(hpos, pp)), bl));
    const a0 = P(fm.atoms[frag.anchor]);
    const map = new Map<number, number>();
    fm.atoms.forEach((a, k) => {
      if (k === frag.dummy) return;
      const q = v.add(anchorPos, v.sub(rotatePoint(P(a), a0, axis, ang), a0));
      this.mol.atoms.push({ el: a.el, x: q[0], y: q[1], z: q[2] });
      map.set(k, this.mol.atoms.length - 1);
    });
    for (const b of fm.bonds) {
      if (b.i === frag.dummy || b.j === frag.dummy) continue;
      this.mol.bonds.push({ i: map.get(b.i)!, j: map.get(b.j)!, order: b.order });
    }
    this.mol.bonds.push({ i: parent, j: map.get(frag.anchor)!, order: 1 });
    this.mol.charge += fm.charge || 0;
    this.emit('change', { topology: true });
    if (removeH !== null) {
      // remove H without a second undo entry
      const stack = this.undoStack.length;
      this.removeAtoms([removeH]);
      this.undoStack.length = stack;
    }
  }

  // ---- fragments ----------------------------------------------------------------------
  fragmentOf(start: number, { cut = null, minOrder = 0.5 }: { cut?: number[] | null; minOrder?: number } = {}): number[] {
    // atoms reachable from start without crossing the cut bond [i,j]
    const seen = new Set<number>([start]);
    const stack = [start];
    while (stack.length) {
      const a = stack.pop()!;
      for (const b of this.neighbors(a, minOrder)) {
        if (cut && ((a === cut[0] && b === cut[1]) || (a === cut[1] && b === cut[0]))) continue;
        if (!seen.has(b)) { seen.add(b); stack.push(b); }
      }
    }
    return [...seen];
  }
  fragments(minOrder = 0.5): number[][] {
    const seen = new Set<number>();
    const out: number[][] = [];
    this.mol.atoms.forEach((_, i) => {
      if (seen.has(i)) return;
      const f = this.fragmentOf(i, { minOrder });
      f.forEach((a) => seen.add(a));
      out.push(f);
    });
    return out;
  }

  // which atoms move when changing a coordinate about bond (a,b):
  // mode 'auto' = smaller side; 'a' = a's side; 'b' = b's side; 'both' = both halves symmetric
  movingSide(a: number, b: number, mode = 'auto'): { ring?: boolean; A: number[]; B: number[] } {
    const sideB = this.fragmentOf(b, { cut: [a, b] });
    const sideA = this.fragmentOf(a, { cut: [a, b] });
    const ring = sideB.includes(a);
    if (ring) return { ring: true, A: [a], B: [b] };
    if (mode === 'a') return { A: sideA, B: [] };
    if (mode === 'b') return { A: [], B: sideB };
    if (mode === 'both') return { A: sideA, B: sideB };
    return sideB.length <= sideA.length ? { A: [], B: sideB } : { A: sideA, B: [] };
  }

  // ---- GaussView-style coordinate setters (SmartSlide displacement per end) -------------
  // An end spec says how one terminal atom of the coordinate moves:
  //   distance:          'group' (translate its side) | 'atom' (that atom only) | 'fixed'
  //   angle / dihedral:  'rotgroup' (rotate its side) | 'rotatom' (that atom only)
  //                      | 'transgroup' (rotate the atom, carry its substituents by translation) | 'fixed'
  // The legacy string modes 'auto' | 'a' | 'b' | 'both' still work and map onto these.
  // When both ends move, each takes half the change.

  // atoms on x's side of bond x-y (just [x] if x-y is in a ring)
  endGroup(x: number, y: number): number[] {
    const g = this.fragmentOf(x, { cut: [x, y] });
    return g.includes(y) ? [x] : g;
  }

  _ends(mode: EndMode | undefined, sizeA: number, sizeB: number, group: string): { ea: string; eb: string } {
    if (mode && typeof mode === 'object') return { ea: mode.a || 'fixed', eb: mode.b || 'fixed' };
    if (mode === 'a') return { ea: group, eb: 'fixed' };
    if (mode === 'b') return { ea: 'fixed', eb: group };
    if (mode === 'both') return { ea: group, eb: group };
    return sizeB <= sizeA ? { ea: 'fixed', eb: group } : { ea: group, eb: 'fixed' };
  }

  // Moving a bonded pair re-derives the bond order from the new length (inverse Pauling).
  setDistance(a: number, b: number, target: number, mode: EndMode = 'auto', { reorder = true }: { reorder?: boolean } = {}) {
    const pa = this.pos(a), pb = this.pos(b);
    const u = v.unit(v.sub(pb, pa));
    const delta = target - distance(pa, pb);
    const gA = this.endGroup(a, b), gB = this.endGroup(b, a);
    const { ea, eb } = this._ends(mode, gA.length, gB.length, 'group');
    const n = Number(ea !== 'fixed') + Number(eb !== 'fixed');
    if (!n) return;
    const move = (spec: string, x: number, g: number[], sign: number) => {
      if (spec === 'fixed') return;
      const d = v.scale(u, (sign * delta) / n);
      for (const i of (spec === 'atom' ? [x] : g)) this.setPos(i, v.add(this.pos(i), d));
    };
    move(eb, b, gB, +1);
    move(ea, a, gA, -1);
    this.emit('change', { geometry: true });
    const k = this.bondIndex(a, b);
    if (reorder && k >= 0) {
      const n = orderFromLength(this.mol.atoms[a].el, this.mol.atoms[b].el, distance(this.pos(a), this.pos(b)));
      if (n !== this.mol.bonds[k].order) { this.mol.bonds[k].order = n; this.emit('change', { topology: true, bond: [a, b] }); }
    }
  }

  // rotate end atom x (side group g, substituents sub) about axis through center by ang
  _rotEnd(spec: string, x: number, g: number[], center: Vec3, axis: Vec3, ang: number) {
    if (spec === 'fixed' || !ang) return;
    if (spec === 'rotatom') { this.setPos(x, rotatePoint(this.pos(x), center, axis, ang)); return; }
    if (spec === 'transgroup') {
      const old = this.pos(x);
      const d = v.sub(rotatePoint(old, center, axis, ang), old);
      for (const i of g) this.setPos(i, v.add(this.pos(i), d));
      return;
    }
    for (const i of g) this.setPos(i, rotatePoint(this.pos(i), center, axis, ang));
  }

  setAngle(a: number, b: number, c: number, targetDeg: number, mode: EndMode = 'auto') {
    const cur = angle(this.pos(a), this.pos(b), this.pos(c));
    const delta = (targetDeg - cur) * Math.PI / 180;
    let axis = v.cross(v.sub(this.pos(a), this.pos(b)), v.sub(this.pos(c), this.pos(b)));
    if (v.norm(axis) < 1e-6) axis = v.cross(v.sub(this.pos(a), this.pos(b)), [0, 0, 1]);
    const center = this.pos(b);
    const gA = this.endGroup(a, b), gC = this.endGroup(c, b);
    const { ea, eb: ec } = this._ends(mode, gA.length, gC.length, 'rotgroup');
    const n = Number(ea !== 'fixed') + Number(ec !== 'fixed');
    if (!n) return;
    this._rotEnd(ec, c, gC, center, axis, delta / n);
    this._rotEnd(ea, a, gA, center, axis, -delta / n);
    this.emit('change', { geometry: true });
  }

  setDihedral(a: number, b: number, c: number, d: number, targetDeg: number, mode: EndMode = 'auto') {
    const cur = dihedral(this.pos(a), this.pos(b), this.pos(c), this.pos(d));
    let delta = targetDeg - cur;
    delta = ((delta + 540) % 360) - 180;
    const rad = delta * Math.PI / 180;
    const axis = v.sub(this.pos(c), this.pos(b));
    const pb = this.pos(b);
    // 'rotgroup' turns everything on that side of the b-c bond; the others act on a or d alone
    const sideD = this.fragmentOf(c, { cut: [b, c] });
    const sideA = this.fragmentOf(b, { cut: [b, c] });
    const ring = sideD.includes(b);
    const { ea, eb: ed } = this._ends(mode, ring ? 1 : sideA.length, ring ? 1 : sideD.length, 'rotgroup');
    const n = Number(ea !== 'fixed') + Number(ed !== 'fixed');
    if (!n) return;
    const groupFor = (spec: string, x: number, side: number[], nb: number) => (spec === 'rotgroup' ? (ring ? [x] : side) : this.endGroup(x, nb));
    this._rotEnd(ed, d, groupFor(ed, d, sideD, c), pb, axis, rad / n);
    this._rotEnd(ea, a, groupFor(ea, a, sideA, b), pb, axis, -rad / n);
    this.emit('change', { geometry: true });
  }
  rotateAtoms(ids: number[], center: Vec3, axis: Vec3, ang: number) {
    for (const i of ids) this.setPos(i, rotatePoint(this.pos(i), center, axis, ang));
    this.emit('change', { geometry: true });
  }
  translateAtoms(ids: number[], d: Vec3) {
    for (const i of ids) this.setPos(i, v.add(this.pos(i), d));
    this.emit('change', { geometry: true });
  }

  measure(ids: number[]): { kind: string; value: number; unit: string } | null {
    const p = ids.map((i) => this.pos(i));
    if (ids.length === 2) return { kind: 'distance', value: distance(p[0], p[1]), unit: 'Å' };
    if (ids.length === 3) return { kind: 'angle', value: angle(p[0], p[1], p[2]), unit: '°' };
    if (ids.length === 4) return { kind: 'dihedral', value: dihedral(p[0], p[1], p[2], p[3]), unit: '°' };
    return null;
  }

  // ---- selection ----------------------------------------------------------------------
  select(ids: number[], { add = false, toggle = false, remove = false }: { add?: boolean; toggle?: boolean; remove?: boolean } = {}) {
    if (!add && !toggle && !remove) this.selection.clear();
    for (const i of ids) {
      if (remove || (toggle && this.selection.has(i))) this.selection.delete(i); else this.selection.add(i);
    }
    this._selOrder = [...(this._selOrder || []).filter((i) => this.selection.has(i)),
      ...ids.filter((i) => this.selection.has(i) && !(this._selOrder || []).includes(i))];
    this.emit('select');
  }
  clearSelection() { this.selection.clear(); this._selOrder = []; this.emit('select'); }
  selectionOrdered() { return (this._selOrder || []).filter((i) => this.selection.has(i)); }

  // ---- restraints ---------------------------------------------------------------------
  addRestraint(r: Restraint) {
    this.checkpoint('restraint');
    const key = (x: Restraint) => x.kind + ':' + x.atoms.join(',');
    this.restraints = this.restraints.filter((x) => key(x) !== key(r));
    this.restraints.push({ k: r.kind === 'distance' ? 10 : 2, source: 'user', ...r });
    this.emit('restraints');
  }
  removeRestraint(idx: number) {
    this.checkpoint('restraint');
    this.restraints.splice(idx, 1);
    this.emit('restraints');
  }
}
