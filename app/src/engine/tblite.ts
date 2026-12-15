// In-process GFN-xTB through tblite compiled to WebAssembly. Port of src/labile/engines/tb.py
// (branch desktop) onto the tblite 0.8 C API exported by app/src/vendor/tblite (see docs/WASM.md).
//
// Method label for every number out of this module: `TBResult.method` ("GFN1-xTB", ...,
// "/ALPB(solvent)" appended when a solvent is set). Units as the reference: coordinates in
// Angstrom on the way in (Bohr inside tblite), energies Hartree, gradient Hartree/Bohr.
//
// Behaviour kept from tb.py: warm start only for small moves (any coordinate > 0.5 Bohr = cold);
// if the SCF fails, a rescue with 1000 iterations and Fermi smearing kT = 0.005 Eh (the smeared
// energy carries a small smearing term), after which the calculator is rebuilt cold so the next
// call is unsmeared; ALPB solvation as tblite.interface does it (version 11 for GFN1/IPEA1, 12
// for GFN2, state gsolv).
//
// Open-shell (uhf > 0) output reproduces the reference literally. tblite's default calculator has
// no spin polarisation, so it has ONE spin channel even for a doublet: orbital energies,
// occupations (alpha + beta summed, an odd electron shows as 1) and coefficients have the closed
// shell shapes. The only open-shell quirk is the bond-order array (n, n, 2), handled in _wbo
// below exactly as tb._wbo does. If a build ever reports two spin channels, the reference's
// `.ravel()` / `.reshape(-1, size)` behaviour is reproduced as well (see `readOrbitals`).

import createTblite from '../vendor/tblite/tblite.mjs';
import { ANGSTROM_TO_BOHR, BOHR_TO_ANGSTROM, HARTREE_TO_EV } from './elements';
import type { MolJSON, Mat, Method, TBResult } from './types';
import { mat } from './types';
import { zOf } from './elements';

/* eslint-disable @typescript-eslint/no-explicit-any */
let M: any = null;
let loading: Promise<void> | null = null;

/** Load the tblite wasm module once (node and worker). Safe to call repeatedly. */
export function loadTblite(): Promise<void> {
  if (M) return Promise.resolve();
  if (!loading) {
    loading = (createTblite() as Promise<any>).then(
      (m) => {
        M = m;
      },
      (e) => {
        loading = null;
        throw e;
      },
    );
  }
  return loading;
}

function mod(): any {
  if (!M) throw new Error('tblite wasm is not loaded: await loadTblite() first');
  return M;
}

// ---- small C API helpers ----------------------------------------------------------------------
// NOTE: the module exports HEAP32 and HEAPF64 only (no HEAPU8); always read M.HEAPxx fresh, the
// views are replaced when the wasm memory grows.

const MSG = 512;

/** Read a message through (handle, char* buf, int* len, hidden Fortran character length).
 *  Finding (2026-12-14): the readable text comes back with 3 or 4 arguments; the 4th is the
 *  hidden length of the Fortran `character(kind=c_char)` buffer and is passed for safety. */
function readMessage(getter: (...a: number[]) => void, handle: number, extra: number[] = []): string {
  const m = mod();
  const buf = m._malloc(MSG);
  const pl = m._malloc(4);
  try {
    for (let i = 0; i < MSG; i++) m.setValue(buf + i, 0, 'i8');
    m.HEAP32[pl >> 2] = MSG;
    getter(handle, ...extra, buf, pl, MSG);
    return m.UTF8ToString(buf);
  } finally {
    m._free(buf);
    m._free(pl);
  }
}

function withCString<T>(s: string, f: (p: number) => T): T {
  const m = mod();
  const bytes = new TextEncoder().encode(s);
  const p = m._malloc(bytes.length + 1);
  for (let i = 0; i < bytes.length; i++) m.setValue(p + i, bytes[i], 'i8');
  m.setValue(p + bytes.length, 0, 'i8');
  try {
    return f(p);
  } finally {
    m._free(p);
  }
}

function freeHandle(fn: string, h: number): void {
  const m = mod();
  const p = m._malloc(4);
  m.HEAP32[p >> 2] = h;
  m[fn](p);
  m._free(p);
}

/** numpy `round(x, d)`: scale, round half to even, unscale. */
export function npRound(x: number, d: number): number {
  const s = 10 ** d;
  const y = x * s;
  const f = Math.floor(y);
  const diff = y - f;
  const r = diff < 0.5 ? f : diff > 0.5 ? f + 1 : f % 2 === 0 ? f : f + 1;
  return r / s;
}

type Entry = { d1: number; d2: number; d3: number; data: Float64Array };

// ---- the calculator ---------------------------------------------------------------------------

export interface TBOptions {
  charge?: number;
  uhf?: number;
  method?: Method;
  solvent?: string | null;
  accuracy?: number;
}

export class TB {
  readonly numbers: number[];
  readonly charge: number;
  readonly uhf: number;
  readonly method: Method;
  readonly solvent: string | null;
  readonly accuracy: number;
  readonly n: number;

  private err: number;
  private ctx: number;
  private pNum: number;
  private pXyz: number;
  private pQ: number;
  private pU: number;
  private pE: number;
  private pG: number;
  private mol = 0;
  private calc = 0;
  private res = 0;
  private last: Float64Array | null = null;
  private disposed = false;

  constructor(numbers: ArrayLike<number>, opts: TBOptions = {}) {
    const m = mod();
    this.numbers = Array.from(numbers);
    this.n = this.numbers.length;
    this.charge = Math.trunc(opts.charge ?? 0); // int(charge), as the reference
    this.uhf = Math.trunc(opts.uhf ?? 0);
    this.method = opts.method ?? 'GFN1-xTB';
    this.solvent = opts.solvent ?? null;
    this.accuracy = opts.accuracy ?? 1.0;
    if (!['GFN1-xTB', 'GFN2-xTB', 'IPEA1-xTB'].includes(this.method)) {
      throw new Error(`tblite: method ${JSON.stringify(this.method)} is not available (GFN1-xTB, GFN2-xTB, IPEA1-xTB)`);
    }
    const n = this.n;
    this.err = m._tblite_new_error();
    this.ctx = m._tblite_new_context();
    m._tblite_set_context_verbosity(this.ctx, 0);
    this.pNum = m._malloc(4 * Math.max(n, 1));
    this.pXyz = m._malloc(24 * Math.max(n, 1));
    this.pQ = m._malloc(8);
    this.pU = m._malloc(4);
    this.pE = m._malloc(8);
    this.pG = m._malloc(24 * Math.max(n, 1));
    m.HEAP32.set(this.numbers, this.pNum >> 2);
    m.HEAPF64[this.pQ >> 3] = this.charge;
    m.HEAP32[this.pU >> 2] = this.uhf;
  }

  /** Method label carried by every result, e.g. "GFN2-xTB/ALPB(water)". */
  get label(): string {
    return this.method + (this.solvent ? `/ALPB(${this.solvent})` : '');
  }

  // -- error plumbing (tb.py gets these as TBLiteRuntimeError) --
  private errText(): string {
    const m = mod();
    const t = readMessage((e, b, l, h) => m._tblite_get_error(e, b, l, h), this.err);
    // a fresh handle: the old one stays flagged until cleared
    freeHandle('_tblite_delete_error', this.err);
    this.err = m._tblite_new_error();
    return t;
  }
  private checkErr(what: string): void {
    const m = mod();
    if (m._tblite_check_error(this.err)) throw new Error(`tblite: ${what}: ${this.errText()}`);
  }
  private ctxText(): string {
    const m = mod();
    return readMessage((c, b, l, h) => m._tblite_get_context_error(c, b, l, h), this.ctx);
  }
  private ctxFailed(): string | null {
    const m = mod();
    return m._tblite_check_context(this.ctx) ? this.ctxText() || 'unknown error' : null;
  }

  // -- construction of structure / calculator --
  private ensureStructure(): void {
    if (this.mol) return;
    const m = mod();
    this.mol = m._tblite_new_structure(this.err, this.n, this.pNum, this.pXyz, this.pQ, this.pU, 0, 0);
    this.checkErr('could not build the structure');
  }

  /** tb.TB._make: new calculator, verbosity 0, accuracy, ALPB. `hot` adds the smeared rescue. */
  private makeCalc(hot: boolean): void {
    const m = mod();
    this.ensureStructure();
    if (this.calc) {
      freeHandle('_tblite_delete_calculator', this.calc);
      this.calc = 0;
    }
    const ctor = {
      'GFN1-xTB': '_tblite_new_gfn1_calculator',
      'GFN2-xTB': '_tblite_new_gfn2_calculator',
      'IPEA1-xTB': '_tblite_new_ipea1_calculator',
    }[this.method];
    this.calc = m[ctor](this.ctx, this.mol, 0);
    let f = this.ctxFailed();
    if (f || !this.calc) throw new Error(`tblite: could not set up ${this.method}: ${f ?? 'null calculator'}`);
    m._tblite_set_calculator_accuracy(this.ctx, this.calc, this.accuracy);
    if (hot) {
      m._tblite_set_calculator_max_iter(this.ctx, this.calc, 1000);
      m._tblite_set_calculator_temperature(this.ctx, this.calc, 0.005);
    }
    if (this.solvent) {
      const version = 10 + (this.method === 'GFN2-xTB' ? 2 : 1); // ALPB, as tblite.interface does
      const cont = withCString(this.solvent, (ps) => m._tblite_new_alpb_solvation_solvent(this.err, this.mol, ps, version, 1));
      this.checkErr(`ALPB solvent ${JSON.stringify(this.solvent)}`);
      const pc = m._malloc(4);
      m.HEAP32[pc >> 2] = cont;
      m._tblite_calculator_push_back(this.ctx, this.calc, pc);
      m._free(pc);
      f = this.ctxFailed();
      if (f) throw new Error(`tblite: could not add ALPB(${this.solvent}): ${f}`);
    }
    f = this.ctxFailed();
    if (f) throw new Error(`tblite: ${this.method} setup failed: ${f}`);
  }

  private newResult(): void {
    if (this.res) freeHandle('_tblite_delete_result', this.res);
    this.res = mod()._tblite_new_result();
  }

  /** One singlepoint into this.res; returns null on success or the tblite error text. */
  private run(): string | null {
    mod()._tblite_get_singlepoint(this.ctx, this.mol, this.calc, this.res);
    return this.ctxFailed();
  }

  /** tb.TB._fresh: cold calculator, then the smeared rescue if the SCF fails. */
  private fresh(): void {
    this.makeCalc(false);
    this.newResult();
    const f = this.run();
    if (f === null) return;
    this.makeCalc(true);
    this.newResult();
    const f2 = this.run();
    // The smeared result is kept as the restart guess; the calculator is rebuilt cold so that the
    // next call is unsmeared (tb.py keeps the cold calculator and drops the hot one: same effect).
    this.makeCalc(false);
    if (f2 !== null) throw new Error(`tblite: SCF did not converge (${this.method}): ${f2} (first attempt: ${f})`);
  }

  /** Energy, gradient, charges (and with `full` the orbital data, Wiberg orders and dipole). */
  compute(coordsAng: ArrayLike<number>[], opts: { full?: boolean } = {}): TBResult {
    if (this.disposed) throw new Error('tblite: calculator disposed');
    const full = opts.full ?? true;
    const m = mod();
    const n = this.n;
    if (coordsAng.length !== n) throw new Error(`tblite: ${coordsAng.length} coordinates for ${n} atoms`);
    const xyz = new Float64Array(3 * n);
    for (let i = 0; i < n; i++) {
      xyz[3 * i] = coordsAng[i][0] * ANGSTROM_TO_BOHR;
      xyz[3 * i + 1] = coordsAng[i][1] * ANGSTROM_TO_BOHR;
      xyz[3 * i + 2] = coordsAng[i][2] * ANGSTROM_TO_BOHR;
    }
    m.HEAPF64.set(xyz, this.pXyz >> 3);
    if (!this.calc) {
      this.ensureStructure();
      this.fresh();
    } else {
      m._tblite_update_structure_geometry(this.err, this.mol, this.pXyz, 0);
      this.checkErr('could not update the geometry');
      // Warm start only for small moves: a big jump can land SCF in the wrong state.
      let big = this.last === null;
      if (this.last) {
        for (let k = 0; k < xyz.length; k++) {
          if (Math.abs(xyz[k] - this.last[k]) > 0.5) {
            big = true;
            break;
          }
        }
      }
      if (big) this.newResult();
      if (this.run() !== null) this.fresh();
    }
    this.last = xyz;
    return this.collect(full);
  }

  private collect(full: boolean): TBResult {
    const m = mod();
    const n = this.n;
    m._tblite_get_result_energy(this.err, this.res, this.pE);
    this.checkErr('energy');
    const energy: number = m.HEAPF64[this.pE >> 3];
    m._tblite_get_result_gradient(this.err, this.res, this.pG);
    this.checkErr('gradient');
    const gradient = m.HEAPF64.slice(this.pG >> 3, (this.pG >> 3) + 3 * n) as Float64Array;
    const charges = this.readDoubles('_tblite_get_result_charges', n, 'charges');
    const out: TBResult = {
      method: this.label,
      energy,
      gradient,
      charges,
      wbo: mat(0, 0),
      orbitalEnergies: new Float64Array(0),
      occupations: new Float64Array(0),
      coefficients: mat(0, 0),
      dipole: new Float64Array(0),
    };
    if (!full) return out;
    const dict = this.postProcessing();
    const bo = dict.get('bond-orders');
    if (!bo) throw new Error('tblite: bond orders were not calculated');
    out.wbo = wboFromEntry(bo);
    const dip = dict.get('molecular-dipole');
    if (!dip) throw new Error('tblite: molecular dipole was not calculated');
    out.dipole = dip.data.slice(0, dip.d1);
    this.readOrbitals(out);
    return out;
  }

  private readDoubles(fn: string, len: number, what: string): Float64Array {
    const m = mod();
    const p = m._malloc(8 * Math.max(len, 1));
    try {
      m[fn](this.err, this.res, p);
      this.checkErr(what);
      return m.HEAPF64.slice(p >> 3, (p >> 3) + len) as Float64Array;
    } finally {
      m._free(p);
    }
  }

  private readInt(fn: string): number {
    const m = mod();
    const p = m._malloc(4);
    try {
      m[fn](this.err, this.res, p);
      this.checkErr(fn);
      return m.HEAP32[p >> 2] as number;
    } finally {
      m._free(p);
    }
  }

  /** tblite.library.get_post_processing_dict: label -> array (flat buffer + 3 dims). */
  private postProcessing(): Map<string, Entry> {
    const m = mod();
    const out = new Map<string, Entry>();
    const dict = m._tblite_get_post_processing_dict(this.err, this.res);
    this.checkErr('post-processing dictionary');
    const pi = m._malloc(16); // index, dim1, dim2, dim3
    const pb = m._malloc(MSG);
    const pl = m._malloc(4);
    try {
      const nent: number = m._tblite_get_n_entries_dict(this.err, dict);
      this.checkErr('dictionary size');
      for (let i = 1; i <= nent; i++) {
        m.HEAP32[pi >> 2] = i;
        m._tblite_get_array_size_index(this.err, dict, pi, pi + 4, pi + 8, pi + 12);
        this.checkErr('dictionary entry size');
        const d1: number = m.HEAP32[(pi + 4) >> 2], d2: number = m.HEAP32[(pi + 8) >> 2], d3: number = m.HEAP32[(pi + 12) >> 2];
        const len = d1 * (d2 || 1) * (d3 || 1);
        const pd = m._malloc(8 * Math.max(len, 1));
        let data: Float64Array;
        try {
          m._tblite_get_array_entry_index(this.err, dict, pi, pd);
          this.checkErr('dictionary entry');
          data = m.HEAPF64.slice(pd >> 3, (pd >> 3) + len) as Float64Array;
        } finally {
          m._free(pd);
        }
        for (let k = 0; k < MSG; k++) m.setValue(pb + k, 0, 'i8');
        m.HEAP32[pl >> 2] = MSG;
        m._tblite_get_label_entry_index(this.err, dict, pi, pb, pl, MSG);
        this.checkErr('dictionary label');
        out.set(m.UTF8ToString(pb), { d1, d2, d3, data });
      }
    } finally {
      m._free(pi);
      m._free(pb);
      m._free(pl);
      freeHandle('_tblite_delete_double_dictionary', dict);
    }
    return out;
  }

  /** Orbital energies / occupations / coefficients exactly as tb.compute shapes them. */
  private readOrbitals(out: TBResult): void {
    const m = mod();
    const nao = this.readInt('_tblite_get_result_number_of_orbitals');
    const nspin = this.readInt('_tblite_get_result_number_of_spins');
    // orbital energies: buffer (nspin, nao); the reference ravels it (one channel: nao values)
    out.orbitalEnergies = this.readDoubles('_tblite_get_result_orbital_energies', nspin * nao, 'orbital energies');
    // occupations: buffer (2, nao); one channel -> sum over the two rows, else the 2*nao buffer
    const occ = this.readDoubles('_tblite_get_result_orbital_occupations', 2 * nao, 'orbital occupations');
    if (nspin === 1) {
      const o = new Float64Array(nao);
      for (let k = 0; k < nao; k++) o[k] = occ[k] + occ[nao + k];
      out.occupations = o;
    } else {
      out.occupations = occ;
    }
    // coefficients: Fortran (ao, mo, spin) read as C (spin, mo, ao), swapaxes(1, 2) -> (spin, ao, mo),
    // C-order ravel, reshape(-1, orbital_energies.size). One channel: C[ao][mo] = buf[mo * nao + ao].
    const buf = this.readDoubles('_tblite_get_result_orbital_coefficients', nspin * nao * nao, 'orbital coefficients');
    const flat = new Float64Array(nspin * nao * nao);
    let k = 0;
    for (let s = 0; s < nspin; s++) for (let ao = 0; ao < nao; ao++) for (let mo = 0; mo < nao; mo++) flat[k++] = buf[s * nao * nao + mo * nao + ao];
    const cols = out.orbitalEnergies.length;
    out.coefficients = mat(flat.length / cols, cols, flat);
    void m;
  }

  dispose(): void {
    if (this.disposed) return;
    this.disposed = true;
    const m = mod();
    if (this.res) freeHandle('_tblite_delete_result', this.res);
    if (this.calc) freeHandle('_tblite_delete_calculator', this.calc);
    if (this.mol) freeHandle('_tblite_delete_structure', this.mol);
    freeHandle('_tblite_delete_context', this.ctx);
    freeHandle('_tblite_delete_error', this.err);
    for (const p of [this.pNum, this.pXyz, this.pQ, this.pU, this.pE, this.pG]) m._free(p);
    this.res = this.calc = this.mol = 0;
  }
}

/** tb._wbo. tblite reports open-shell orders with shape (n, n, 2) but the buffer is laid out
 *  (2, n, n) in C order; the reference reshapes and sums the spin blocks. A closed-shell entry
 *  (n, n, 1) is the buffer read as (n, n). Both are symmetric, so the buffer is read row-major. */
function wboFromEntry(e: Entry): Mat {
  const n = e.d1;
  const out = mat(n, n);
  const blocks = e.d3 > 0 ? e.d3 : 1;
  for (let s = 0; s < blocks; s++) for (let k = 0; k < n * n; k++) out.a[k] += e.data[s * n * n + k];
  return out;
}

// ---- calculator cache and single points (tb.calculator_for / tb.singlepoint) ------------------

const CACHE = new Map<string, TB>();

export function calculatorFor(mol: MolJSON, method: Method = 'GFN1-xTB', solvent: string | null = null): TB {
  if (mol.charge === undefined || mol.charge === null) throw new Error('charge is required and is never inferred');
  const numbers = mol.atoms.map((a) => zOf(a.el));
  const uhf = Math.trunc(mol.mult ?? 1) - 1; // Molecule.uhf = mult - 1
  const key = JSON.stringify([numbers, mol.charge, uhf, method, solvent]);
  let tb = CACHE.get(key);
  if (!tb) {
    if (CACHE.size > 32) clearCalculatorCache(); // reference: clear when len > 32
    tb = new TB(numbers, { charge: mol.charge, uhf, method, solvent });
    CACHE.set(key, tb);
  }
  return tb;
}

export function clearCalculatorCache(): void {
  for (const tb of CACHE.values()) tb.dispose();
  CACHE.clear();
}

/** Single point of a molecule JSON (charge required, uhf = mult - 1), cached warm calculator. */
export function singlepoint(mol: MolJSON, method: Method = 'GFN1-xTB', solvent: string | null = null): TBResult {
  const tb = calculatorFor(mol, method, solvent);
  return tb.compute(mol.atoms.map((a) => [a.x, a.y, a.z]));
}

// ---- TBResult helpers (tb.TBResult.homo / bond_orders / summary) ------------------------------

/** Index of the highest orbital with occupation > 0.5, or -1. */
export function homo(r: TBResult): number {
  let h = -1;
  for (let k = 0; k < r.occupations.length; k++) if (r.occupations[k] > 0.5) h = k;
  return h;
}

/** Wiberg orders >= floor as [i, j, order] with i < j (tb.TBResult.bond_orders). */
export function bondOrders(r: TBResult, floor = 0.05): [number, number, number][] {
  const n = r.wbo.n;
  const out: [number, number, number][] = [];
  for (let i = 0; i < n; i++) for (let j = i + 1; j < n; j++) if (r.wbo.a[i * n + j] >= floor) out.push([i, j, r.wbo.a[i * n + j]]);
  return out;
}

/** Forces in eV/A, -gradient converted (TBResult.forces_ev_per_a), flat atom-major. */
export function forcesEvPerA(r: TBResult): Float64Array {
  const s = -HARTREE_TO_EV / BOHR_TO_ANGSTROM;
  return Float64Array.from(r.gradient, (g) => g * s);
}

export interface TBSummary {
  method: string;
  energy_hartree: number;
  homo: number;
  gap_ev: number | null;
  orbital_energies_ev: number[];
  occupations: number[];
  charges: number[];
  dipole_debye: number;
}

/** tb.TBResult.summary (same rounding: numpy round half to even). */
export function summary(r: TBResult): TBSummary {
  const h = homo(r);
  const e = r.orbitalEnergies;
  const dn = Math.hypot(r.dipole[0], r.dipole[1], r.dipole[2]);
  return {
    method: r.method,
    energy_hartree: r.energy,
    homo: h,
    gap_ev: h >= 0 && h < e.length - 1 ? (e[h + 1] - e[h]) * 27.211386245988 : null,
    orbital_energies_ev: Array.from(e, (x) => npRound(x * 27.211386245988, 4)),
    occupations: Array.from(r.occupations, (x) => npRound(x, 3)),
    charges: Array.from(r.charges, (x) => npRound(x, 4)),
    dipole_debye: dn * 2.541746,
  };
}
