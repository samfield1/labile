// Restrained relaxation: port of src/labile/tsclean.py (branch desktop): Restraint,
// restraint_energy_forces, Potential, fire_lbfgs (it is L-BFGS with a trust cap, despite the
// name), relax and OptResult.to_json. Units as the reference: coordinates Angstrom, energies and
// forces in eV and eV/Angstrom inside the optimiser, restraint k in eV/A^2 (distance) or eV/rad^2
// (angle, dihedral), targets in Angstrom / degrees. The restraint energy is reported separately
// and never added to a reported energy; every frame carries the method label of the energy.
//
// Constants: tsclean imports HARTREE_TO_EV / BOHR_TO_ANGSTROM from elements.py, and
// TBResult.forces_ev_per_a uses the literal 27.211386245988 (== HARTREE_TO_EV); elements.ts
// matches, so nothing here defines its own.

import { BOHR_TO_ANGSTROM, HARTREE_TO_EV, zOf } from './elements';
import { TB, bondOrders, type TBOptions } from './tblite';
import type { Frame, MolJSON, Method, TBResult } from './types';

// ---- restraints -------------------------------------------------------------------------------

export type RestraintKind = 'distance' | 'angle' | 'dihedral';

/** tsclean.Restraint. Harmonic: k * (value - target)^2. */
export interface Restraint {
  kind: RestraintKind;
  atoms: number[];
  target: number; // A (distance) or degrees (angle, dihedral)
  k: number; // eV/A^2 (distance), eV/rad^2 (angle, dihedral)
  source: string; // 'user' | 'partial-bond'
}

export function restraintToJSON(r: Restraint): Record<string, unknown> {
  return { kind: r.kind, atoms: [...r.atoms], target: r.target, k: r.k, source: r.source };
}

/** tsclean.Restraint.from_json (k defaults to 5.0, source to 'user'; missing keys throw). */
export function restraintFromJSON(d: any): Restraint {
  if (d == null || d.kind === undefined || d.atoms === undefined || d.target === undefined) {
    throw new Error(`bad restraint: ${JSON.stringify(d)}`);
  }
  if (!['distance', 'angle', 'dihedral'].includes(d.kind)) throw new Error(`unknown restraint kind ${JSON.stringify(d.kind)}`);
  return {
    kind: d.kind,
    atoms: (d.atoms as number[]).map((a) => Math.trunc(Number(a))),
    target: Number(d.target),
    k: d.k === undefined ? 5.0 : Number(d.k),
    source: d.source ?? 'user',
  };
}

type V3 = [number, number, number];
const sub = (x: Float64Array, i: number, j: number): V3 => [x[3 * i] - x[3 * j], x[3 * i + 1] - x[3 * j + 1], x[3 * i + 2] - x[3 * j + 2]];
const dot3 = (a: V3, b: V3) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
const norm3 = (a: V3) => Math.sqrt(dot3(a, a));
/** Python's `%` (result takes the sign of the divisor). */
const pmod = (a: number, b: number) => ((a % b) + b) % b;

function angleAndGrad(x: Float64Array, i: number, j: number, k: number): { th: number; gi: V3; gj: V3; gk: V3 } {
  const a = sub(x, i, j);
  const b = sub(x, k, j);
  const na = norm3(a), nb = norm3(b);
  const cos = Math.min(1.0, Math.max(-1.0, dot3(a, b) / (na * nb)));
  const th = Math.acos(cos);
  const s = Math.max(Math.sin(th), 1e-8);
  const gi: V3 = [0, 0, 0], gk: V3 = [0, 0, 0], gj: V3 = [0, 0, 0];
  for (let c = 0; c < 3; c++) {
    gi[c] = -(b[c] / (na * nb) - (cos * a[c]) / (na * na)) / s;
    gk[c] = -(a[c] / (na * nb) - (cos * b[c]) / (nb * nb)) / s;
    gj[c] = -gi[c] - gk[c];
  }
  return { th, gi, gj, gk };
}

/** tsclean.dihedral (radians). */
export function dihedral(x: Float64Array, i: number, j: number, k: number, l: number): number {
  const b0 = sub(x, i, j);
  const b1 = sub(x, k, j);
  const b2 = sub(x, l, k);
  const n1 = norm3(b1);
  const b1n: V3 = [b1[0] / n1, b1[1] / n1, b1[2] / n1];
  const p0 = dot3(b0, b1n), p2 = dot3(b2, b1n);
  const v: V3 = [b0[0] - p0 * b1n[0], b0[1] - p0 * b1n[1], b0[2] - p0 * b1n[2]];
  const w: V3 = [b2[0] - p2 * b1n[0], b2[1] - p2 * b1n[1], b2[2] - p2 * b1n[2]];
  const xx = dot3(v, w);
  const cr: V3 = [b1n[1] * v[2] - b1n[2] * v[1], b1n[2] * v[0] - b1n[0] * v[2], b1n[0] * v[1] - b1n[1] * v[0]];
  const yy = dot3(cr, w);
  return Math.atan2(yy, xx);
}

/** Dihedral and its gradient by central differences on the four atoms (as the reference). */
function dihedralGrad(x: Float64Array, i: number, j: number, k: number, l: number, h = 1e-6): { phi: number; g: V3[] } {
  const phi = dihedral(x, i, j, k, l);
  const g: V3[] = [];
  const work = Float64Array.from(x);
  for (const a of [i, j, k, l]) {
    const ga: V3 = [0, 0, 0];
    for (let d = 0; d < 3; d++) {
      const orig = work[3 * a + d];
      work[3 * a + d] = orig + h;
      const fp = dihedral(work, i, j, k, l);
      work[3 * a + d] = orig - h;
      const fm = dihedral(work, i, j, k, l);
      work[3 * a + d] = orig;
      const dp = pmod(fp - fm + Math.PI, 2 * Math.PI);
      ga[d] = (dp - Math.PI) / (2 * h);
    }
    g.push(ga);
  }
  return { phi, g };
}

/** tsclean.restraint_energy_forces: energy (eV) and forces (eV/A, flat atom-major) at x (A). */
export function restraintEnergyForces(restraints: Restraint[], x: Float64Array): { e: number; f: Float64Array } {
  let e = 0;
  const f = new Float64Array(x.length);
  for (const r of restraints) {
    if (r.kind === 'distance') {
      const [i, j] = r.atoms;
      const v = sub(x, i, j);
      const d = norm3(v);
      const den = Math.max(d, 1e-12);
      const dd = d - r.target;
      e += r.k * dd * dd;
      for (let c = 0; c < 3; c++) {
        const u = v[c] / den;
        f[3 * i + c] -= 2 * r.k * dd * u;
        f[3 * j + c] += 2 * r.k * dd * u;
      }
    } else if (r.kind === 'angle') {
      const [i, j, k] = r.atoms;
      const { th, gi, gj, gk } = angleAndGrad(x, i, j, k);
      const dd = th - (r.target * Math.PI) / 180;
      e += r.k * dd * dd;
      for (let c = 0; c < 3; c++) {
        f[3 * i + c] -= 2 * r.k * dd * gi[c];
        f[3 * j + c] -= 2 * r.k * dd * gj[c];
        f[3 * k + c] -= 2 * r.k * dd * gk[c];
      }
    } else if (r.kind === 'dihedral') {
      const [i, j, k, l] = r.atoms;
      const { phi, g } = dihedralGrad(x, i, j, k, l);
      const dd = pmod(phi - (r.target * Math.PI) / 180 + Math.PI, 2 * Math.PI) - Math.PI;
      e += r.k * dd * dd;
      [i, j, k, l].forEach((a, q) => {
        for (let c = 0; c < 3; c++) f[3 * a + c] -= 2 * r.k * dd * g[q][c];
      });
    }
  }
  return { e, f };
}

// ---- potential: tblite + restraints -----------------------------------------------------------

/** tsclean.Potential: energy/forces in eV and eV/A, tblite plus restraints. Counts calls. */
export class Potential {
  calls = 0;
  last: TBResult | null = null;
  lastRestraintE = 0;
  constructor(
    readonly calc: TB,
    readonly restraints: Restraint[],
  ) {}

  /** x: flat atom-major Angstrom. Returns total eV and forces eV/A. Energies and gradient come
   *  from `compute({full:false})`: identical numbers to a full compute, minus the orbital data. */
  call(x: Float64Array): { e: number; f: Float64Array } {
    this.calls++;
    const n = x.length / 3;
    const rows: Float64Array[] = [];
    for (let i = 0; i < n; i++) rows.push(x.subarray(3 * i, 3 * i + 3));
    const r = this.calc.compute(rows, { full: false });
    this.last = r;
    const s = -HARTREE_TO_EV / BOHR_TO_ANGSTROM; // forces_ev_per_a
    const { e: er, f: fr } = restraintEnergyForces(this.restraints, x);
    this.lastRestraintE = er;
    const f = new Float64Array(x.length);
    for (let k = 0; k < f.length; k++) f[k] = r.gradient[k] * s + fr[k];
    return { e: r.energy * HARTREE_TO_EV + er, f };
  }
}

// ---- optimiser --------------------------------------------------------------------------------

function fmaxOf(f: Float64Array): number {
  let m = 0;
  for (let i = 0; i < f.length; i += 3) m = Math.max(m, Math.sqrt(f[i] * f[i] + f[i + 1] * f[i + 1] + f[i + 2] * f[i + 2]));
  return m;
}
const dotv = (a: Float64Array, b: Float64Array) => {
  let s = 0;
  for (let k = 0; k < a.length; k++) s += a[k] * b[k];
  return s;
};
function rows(x: Float64Array): number[][] {
  const out: number[][] = [];
  for (let i = 0; i < x.length; i += 3) out.push([x[i], x[i + 1], x[i + 2]]);
  return out;
}

export interface FireOptions {
  fmax?: number; // eV/A, default 0.02
  maxSteps?: number; // default 400
  maxStep?: number; // trust cap, A, default 0.2
  memory?: number; // default 20
  frozen?: number[]; // atom indices
  callback?: (fr: Frame) => void;
}

/** tsclean.fire_lbfgs: L-BFGS in Cartesian coordinates with a trust cap. Units eV, A.
 *  Returns the final coordinates, every frame (the converging frame included, plus a trailing
 *  frame at step = maxSteps when not converged; the callback is not called for that one) and the
 *  convergence flag. */
export function fireLbfgs(pot: Potential, x0: Float64Array, opts: FireOptions = {}): { x: Float64Array; frames: Frame[]; converged: boolean } {
  const fmax = opts.fmax ?? 0.02;
  const maxSteps = opts.maxSteps ?? 400;
  const maxStep = opts.maxStep ?? 0.2;
  const memory = opts.memory ?? 20;
  const N = x0.length;
  const mask = new Float64Array(N).fill(1);
  for (const a of opts.frozen ?? []) for (let c = 0; c < 3; c++) mask[3 * a + c] = 0;
  const apply = (f: Float64Array) => {
    for (let k = 0; k < N; k++) f[k] *= mask[k];
  };
  let x = Float64Array.from(x0);
  let { e, f } = pot.call(x);
  apply(f);
  let sHist: Float64Array[] = [];
  let yHist: Float64Array[] = [];
  const frames: Frame[] = [];
  const frame = (step: number, fm: number): Frame => ({
    step,
    coords: rows(x),
    energy_hartree: (pot.last as TBResult).energy, // unrestrained, method energy
    restraint_ev: pot.lastRestraintE,
    fmax: fm,
    method: (pot.last as TBResult).method,
  });
  for (let step = 0; step < maxSteps; step++) {
    const fm = fmaxOf(f);
    const fr = frame(step, fm);
    frames.push(fr);
    opts.callback?.(fr);
    if (fm < fmax) return { x, frames, converged: true };
    const g = new Float64Array(N);
    for (let k = 0; k < N; k++) g[k] = -f[k];
    const q = Float64Array.from(g);
    const alphas: number[] = [];
    for (let m = sHist.length - 1; m >= 0; m--) {
      const rho = 1.0 / dotv(yHist[m], sHist[m]);
      const a = rho * dotv(sHist[m], q);
      alphas.push(a);
      for (let k = 0; k < N; k++) q[k] -= a * yHist[m][k];
    }
    let gamma: number;
    if (yHist.length) {
      const sl = sHist[sHist.length - 1], yl = yHist[yHist.length - 1];
      gamma = dotv(sl, yl) / dotv(yl, yl);
    } else {
      gamma = 1.0 / 70.0; // ~ inverse of a typical stiffness in eV/A^2
    }
    const r = new Float64Array(N);
    for (let k = 0; k < N; k++) r[k] = gamma * q[k];
    for (let m = 0; m < sHist.length; m++) {
      const rho = 1.0 / dotv(yHist[m], sHist[m]);
      const b = rho * dotv(yHist[m], r);
      const a = alphas[sHist.length - 1 - m]; // zip(..., reversed(alphas))
      for (let k = 0; k < N; k++) r[k] += sHist[m][k] * (a - b);
    }
    let p = new Float64Array(N);
    for (let k = 0; k < N; k++) p[k] = -r[k] * mask[k];
    if (dotv(p, g) > 0) {
      // not a descent direction: reset
      sHist = [];
      yHist = [];
      for (let k = 0; k < N; k++) p[k] = f[k] / 70.0;
    }
    const longest = fmaxOf(p);
    if (longest > maxStep) {
      const sc = maxStep / longest;
      for (let k = 0; k < N; k++) p[k] *= sc;
    }
    let xNew = new Float64Array(N);
    for (let k = 0; k < N; k++) xNew[k] = x[k] + p[k];
    let { e: eNew, f: fNew } = pot.call(xNew);
    apply(fNew);
    if (eNew > e + 1e-4 && step > 0) {
      // backtrack once, then reset memory
      for (let k = 0; k < N; k++) p[k] *= 0.5;
      for (let k = 0; k < N; k++) xNew[k] = x[k] + p[k];
      ({ e: eNew, f: fNew } = pot.call(xNew));
      apply(fNew);
      sHist = [];
      yHist = [];
    }
    const s = new Float64Array(N), y = new Float64Array(N);
    for (let k = 0; k < N; k++) {
      s[k] = xNew[k] - x[k];
      y[k] = f[k] - fNew[k];
    }
    if (dotv(s, y) > 1e-10) {
      sHist.push(s);
      yHist.push(y);
      if (sHist.length > memory) {
        sHist.shift();
        yHist.shift();
      }
    }
    x = xNew;
    e = eNew;
    f = fNew;
  }
  frames.push(frame(maxSteps, fmaxOf(f)));
  return { x, frames, converged: false };
}

// ---- relax ------------------------------------------------------------------------------------

/** Python's round(x, nd) for the wire format: round half to even on the decimal value. */
export function pyRound(x: number, nd: number): number {
  const s = 10 ** nd;
  const t = x * s;
  const fl = Math.floor(t);
  if (t - fl === 0.5 && (fl + 0.5) / s === x) return (fl % 2 === 0 ? fl : fl + 1) / s; // exact tie
  return Number(x.toFixed(nd));
}

/** molecule.Molecule.to_json normalisation of the bond list: (min, max) keys, later duplicates
 *  overwrite earlier ones (dict semantics), orders as floats rounded to 4 dp on output. */
export function normalizedBonds(mol: MolJSON): Map<string, { i: number; j: number; order: number }> {
  const out = new Map<string, { i: number; j: number; order: number }>();
  for (const b of mol.bonds ?? []) {
    const i = Math.min(b.i, b.j), j = Math.max(b.i, b.j);
    out.set(`${i},${j}`, { i, j, order: Number(b.order) });
  }
  return out;
}

/** molecule.Molecule.to_json with new coordinates (bonds kept). */
export function moleculeJSON(mol: MolJSON, x: Float64Array): MolJSON {
  return {
    atoms: mol.atoms.map((a, i) => ({ el: a.el, x: x[3 * i], y: x[3 * i + 1], z: x[3 * i + 2] })),
    bonds: [...normalizedBonds(mol).values()].map((b) => ({ i: b.i, j: b.j, order: pyRound(b.order, 4) })),
    charge: mol.charge,
    mult: mol.mult ?? 1,
    title: mol.title ?? '',
  };
}

/** tsclean.OptResult. toJSON() matches OptResult.to_json field for field. */
export class RelaxResult {
  constructor(
    public mol: MolJSON, // relaxed structure, input bonds kept
    public frames: Frame[],
    public converged: boolean,
    public calls: number,
    public seconds: number,
    public method: string,
    public energyHartree: number,
    public wbo: [number, number, number][], // Wiberg orders >= 0.1
    public note = '',
  ) {}

  toJSON() {
    return {
      molecule: this.mol,
      converged: this.converged,
      calls: this.calls,
      seconds: pyRound(this.seconds, 3),
      method: this.method,
      energy_hartree: this.energyHartree,
      steps: this.frames.length,
      wbo: this.wbo.map(([i, j, o]) => ({ i, j, order: pyRound(o, 3) })),
      note: this.note,
    };
  }
}

export interface RelaxOptions {
  method?: Method;
  solvent?: string | null;
  fmax?: number; // eV/A, default 0.02
  maxSteps?: number; // default 400
  frozen?: number[];
  callback?: (fr: Frame) => void;
  /** Reuse this calculator (the caller keeps ownership); default a fresh one, disposed here.
   *  tsclean.relax takes tb.calculator_for's cached calculator instead; the only effect is the
   *  warm start of the very first call. */
  calc?: TB;
}

/** tsclean.relax: restrained relaxation of a molecule, then a full single point at the result. */
export function relax(mol: MolJSON, restraints: Restraint[] = [], opts: RelaxOptions = {}): RelaxResult {
  const t0 = performance.now();
  if (mol.charge === undefined || mol.charge === null) throw new Error('charge is required and is never inferred');
  const method = opts.method ?? 'GFN1-xTB';
  const solvent = opts.solvent ?? null;
  const own = !opts.calc;
  const topts: TBOptions = { charge: mol.charge, uhf: Math.trunc(mol.mult ?? 1) - 1, method, solvent };
  const calc = opts.calc ?? new TB(mol.atoms.map((a) => zOf(a.el)), topts);
  try {
    const pot = new Potential(calc, restraints);
    const x0 = new Float64Array(3 * mol.atoms.length);
    mol.atoms.forEach((a, i) => {
      x0[3 * i] = a.x;
      x0[3 * i + 1] = a.y;
      x0[3 * i + 2] = a.z;
    });
    const { x, frames, converged } = fireLbfgs(pot, x0, { fmax: opts.fmax ?? 0.02, maxSteps: opts.maxSteps ?? 400, frozen: opts.frozen, callback: opts.callback });
    const out = moleculeJSON(mol, x);
    const final = calc.compute(rows(x));
    return new RelaxResult(out, frames, converged, pot.calls, (performance.now() - t0) / 1000, final.method, final.energy, bondOrders(final, 0.1));
  } finally {
    if (own) calc.dispose();
  }
}
