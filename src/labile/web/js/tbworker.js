// GFN TS in the browser: tblite compiled to WebAssembly, running in a Web Worker.
// A port of the server's 'gfnts' job (server.py) and what it calls: tb.TB (engines/tb.py),
// tsclean.Restraint / restraint_energy_forces / Potential / fire_lbfgs / relax, tsff.ts_length.
// Protocol (ts20 benchmark): GFN1-xTB relax with every partial bond (order < PARTIAL_HI) held at its
// calibrated TS length (k = 30 eV/A^2, fmax 0.03 eV/A, max 300 steps), then a GFN2-xTB single point.
// Messages in:  {id, op: 'gfnts', molecule, solvent}
// Messages out: {id, type: 'frame', ...} during the relax, then {id, type: 'done', result} or {id, type: 'error', error}.

import createTblite from '../vendor/tblite/tblite.mjs';

const HARTREE_TO_EV = 27.211386245988;
const BOHR_TO_ANGSTROM = 0.529177210903;
const ANGSTROM_TO_BOHR = 1 / BOHR_TO_ANGSTROM;

let M = null;
let P = null; // tsparams.json: TS ratio table, covalent radii, symbols
let Z = null; // symbol -> atomic number
async function init() {
  if (M) return;
  const [mod, params] = await Promise.all([
    createTblite(),
    fetch(new URL('../vendor/tblite/tsparams.json', import.meta.url)).then((r) => r.json()),
  ]);
  M = mod;
  P = params;
  Z = Object.fromEntries(Object.entries(P.symbol).map(([z, s]) => [s, +z]));
}

// ---- tblite calculator (engines/tb.py: TB) ----------------------------------------------------
// The C API reports failure through the error / context handles; reading the message text is the
// one call still broken in the wasm build, so failures are reported generically.
class TB {
  constructor(numbers, { charge = 0, uhf = 0, method = 'GFN1-xTB', solvent = null, accuracy = 1.0 } = {}) {
    Object.assign(this, { numbers, charge, uhf, method, solvent, accuracy });
    const n = numbers.length;
    this.n = n;
    this.err = M._tblite_new_error();
    this.ctx = M._tblite_new_context();
    M._tblite_set_context_verbosity(this.ctx, 0);
    this.pNum = M._malloc(4 * n);
    this.pXyz = M._malloc(24 * n);
    this.pQ = M._malloc(8);
    this.pU = M._malloc(4);
    this.pE = M._malloc(8);
    this.pG = M._malloc(24 * n);
    M.HEAP32.set(numbers, this.pNum >> 2);
    M.HEAPF64[this.pQ >> 3] = charge;
    M.HEAP32[this.pU >> 2] = uhf;
    this.mol = 0;
    this.calc = 0;
    this.res = 0;
    this.last = null;
  }
  _setXyz(xyzBohr) { M.HEAPF64.set(xyzBohr, this.pXyz >> 3); }
  _make(hot = false) {
    if (this.calc) this._free(this.calc, '_tblite_delete_calculator');
    if (!this.mol) {
      this.mol = M._tblite_new_structure(this.err, this.n, this.pNum, this.pXyz, this.pQ, this.pU, 0, 0);
      if (M._tblite_check_error(this.err)) throw new Error('tblite: could not build the structure (check charge and multiplicity)');
    }
    const mk = { 'GFN1-xTB': '_tblite_new_gfn1_calculator', 'GFN2-xTB': '_tblite_new_gfn2_calculator' }[this.method];
    this.calc = M[mk](this.ctx, this.mol, 0);
    if (!this.calc || M._tblite_check_context(this.ctx)) throw new Error(`tblite: could not set up ${this.method}`);
    M._tblite_set_calculator_accuracy(this.ctx, this.calc, this.accuracy);
    if (hot) {
      // strained, half-bonded geometries: more cycles and Fermi smearing (kT = 0.005 Eh) converge
      // where the default fails (same fallback as engines/tb.py)
      M._tblite_set_calculator_max_iter(this.ctx, this.calc, 1000);
      M._tblite_set_calculator_temperature(this.ctx, this.calc, 0.005);
    }
    if (this.solvent) {
      const s = this.solvent.toLowerCase();
      const pS = M._malloc(s.length + 1);
      for (let i = 0; i < s.length; i++) M.HEAPU8[pS + i] = s.charCodeAt(i);
      M.HEAPU8[pS + s.length] = 0;
      const version = 10 + (this.method === 'GFN2-xTB' ? 2 : 1); // ALPB, as tblite.interface does
      const cont = M._tblite_new_alpb_solvation_solvent(this.err, this.mol, pS, version, 1);
      M._free(pS);
      if (M._tblite_check_error(this.err) || !cont) throw new Error(`tblite: unknown ALPB solvent "${this.solvent}"`);
      const pc = M._malloc(4);
      M.HEAP32[pc >> 2] = cont;
      M._tblite_calculator_push_back(this.ctx, this.calc, pc);
      M._free(pc);
    }
  }
  _free(h, fn) { const p = M._malloc(4); M.HEAP32[p >> 2] = h; M[fn](p); M._free(p); }
  _run(fresh) {
    if (fresh || !this.res) {
      if (this.res) this._free(this.res, '_tblite_delete_result');
      this.res = M._tblite_new_result();
    }
    M._tblite_get_singlepoint(this.ctx, this.mol, this.calc, this.res);
    return !M._tblite_check_context(this.ctx);
  }
  compute(coordsAng) {
    const xyz = new Float64Array(3 * this.n);
    coordsAng.forEach((p, i) => { xyz[3 * i] = p[0] * ANGSTROM_TO_BOHR; xyz[3 * i + 1] = p[1] * ANGSTROM_TO_BOHR; xyz[3 * i + 2] = p[2] * ANGSTROM_TO_BOHR; });
    this._setXyz(xyz);
    let ok;
    if (!this.calc) {
      this._make();
      ok = this._run(true);
      if (!ok) { this._make(true); ok = this._run(true); this.calc && this._remakeCold(); }
    } else {
      M._tblite_update_structure_geometry(this.err, this.mol, this.pXyz, 0);
      // warm start only for small moves: a big jump can land SCF in the wrong state
      let big = !this.last;
      if (this.last) for (let k = 0; k < xyz.length; k++) if (Math.abs(xyz[k] - this.last[k]) > 0.5) { big = true; break; }
      ok = this._run(big);
      if (!ok) { this._make(true); ok = this._run(true); this._remakeCold(); }
    }
    if (!ok) throw new Error(`tblite: SCF did not converge (${this.method})`);
    this.last = xyz;
    M._tblite_get_result_energy(this.err, this.res, this.pE);
    M._tblite_get_result_gradient(this.err, this.res, this.pG);
    const e = M.HEAPF64[this.pE >> 3];
    const g = M.HEAPF64.slice(this.pG >> 3, (this.pG >> 3) + 3 * this.n);
    return { energy: e, gradient: g, method: this.method + (this.solvent ? `/ALPB(${this.solvent})` : '') };
  }
  // after a smeared rescue the energy carries a small smearing term; rebuild cold for the next call
  _remakeCold() { this._make(false); }
  dispose() {
    if (this.res) this._free(this.res, '_tblite_delete_result');
    if (this.calc) this._free(this.calc, '_tblite_delete_calculator');
    if (this.mol) this._free(this.mol, '_tblite_delete_structure');
    this._free(this.ctx, '_tblite_delete_context');
    this._free(this.err, '_tblite_delete_error');
    for (const p of [this.pNum, this.pXyz, this.pQ, this.pU, this.pE, this.pG]) M._free(p);
  }
}

// ---- restraints (tsclean.restraint_energy_forces; distance only, which is all GFN TS uses) ----
function restraintEF(rs, x) {
  let e = 0;
  const f = x.map(() => [0, 0, 0]);
  for (const r of rs) {
    const [i, j] = r.atoms;
    const v = [x[i][0] - x[j][0], x[i][1] - x[j][1], x[i][2] - x[j][2]];
    const d = Math.hypot(...v);
    const u = v.map((c) => c / Math.max(d, 1e-12));
    const dd = d - r.target;
    e += r.k * dd * dd;
    for (let c = 0; c < 3; c++) { f[i][c] -= 2 * r.k * dd * u[c]; f[j][c] += 2 * r.k * dd * u[c]; }
  }
  return [e, f];
}

function tsLength(z1, z2) {
  const key = [P.symbol[z1], P.symbol[z2]].sort().join('-');
  const r = P.ratio[key] ?? P.default_ratio;
  return r * (P.covalent_radius[z1] + P.covalent_radius[z2]);
}

// ---- potential + L-BFGS (tsclean.Potential, tsclean.fire_lbfgs) -------------------------------
const dot = (a, b) => { let s = 0; for (let k = 0; k < a.length; k++) s += a[k] * b[k]; return s; };
const flat = (x) => x.flat();
const unflat = (v) => { const o = []; for (let k = 0; k < v.length; k += 3) o.push([v[k], v[k + 1], v[k + 2]]); return o; };
const fmaxOf = (f) => Math.max(...f.map((p) => Math.hypot(...p)));

function lbfgs(pot, x0, { fmax = 0.02, maxSteps = 400, maxStep = 0.2, memory = 20, onFrame } = {}) {
  let x = x0.map((p) => p.slice());
  let [e, f] = pot(x);
  let S = [], Y = [];
  for (let step = 0; step < maxSteps; step++) {
    const fm = fmaxOf(f);
    onFrame?.({ step, coords: x, energy_hartree: pot.last.energy, restraint_ev: pot.lastRestraint, fmax: fm, method: pot.last.method });
    if (fm < fmax) return { x, converged: true, steps: step + 1 };
    const g = flat(f).map((c) => -c);
    const q = g.slice();
    const alphas = [];
    for (let k = S.length - 1; k >= 0; k--) {
      const rho = 1 / dot(Y[k], S[k]);
      const a = rho * dot(S[k], q);
      alphas.push(a);
      for (let m = 0; m < q.length; m++) q[m] -= a * Y[k][m];
    }
    const gamma = Y.length ? dot(S[S.length - 1], Y[Y.length - 1]) / dot(Y[Y.length - 1], Y[Y.length - 1]) : 1 / 70;
    const r = q.map((c) => gamma * c);
    for (let k = 0; k < S.length; k++) {
      const rho = 1 / dot(Y[k], S[k]);
      const b = rho * dot(Y[k], r);
      const a = alphas[S.length - 1 - k];
      for (let m = 0; m < r.length; m++) r[m] += S[k][m] * (a - b);
    }
    let p = r.map((c) => -c);
    if (dot(p, g) > 0) { S = []; Y = []; p = flat(f).map((c) => c / 70); } // not a descent direction: reset
    let pp = unflat(p);
    const longest = Math.max(...pp.map((v) => Math.hypot(...v)));
    if (longest > maxStep) pp = pp.map((v) => v.map((c) => c * maxStep / longest));
    let xNew = x.map((v, i) => v.map((c, d) => c + pp[i][d]));
    let [eNew, fNew] = pot(xNew);
    if (eNew > e + 1e-4 && step > 0) { // backtrack once, then reset memory
      pp = pp.map((v) => v.map((c) => c * 0.5));
      xNew = x.map((v, i) => v.map((c, d) => c + pp[i][d]));
      [eNew, fNew] = pot(xNew);
      S = []; Y = [];
    }
    const s = flat(xNew).map((c, k) => c - flat(x)[k]);
    const fl = flat(f), fn = flat(fNew);
    const y = fl.map((c, k) => c - fn[k]);
    if (dot(s, y) > 1e-10) { S.push(s); Y.push(y); if (S.length > memory) { S.shift(); Y.shift(); } }
    x = xNew; e = eNew; f = fNew;
  }
  return { x, converged: false, steps: maxSteps };
}

function potential(calc, restraints) {
  const pot = (x) => {
    pot.calls++;
    const r = calc.compute(x);
    pot.last = r;
    const s = -HARTREE_TO_EV / BOHR_TO_ANGSTROM; // gradient Eh/bohr -> force eV/A
    const f = unflat(Array.from(r.gradient, (c) => c * s));
    const [er, fr] = restraintEF(restraints, x);
    pot.lastRestraint = er;
    return [r.energy * HARTREE_TO_EV + er, f.map((v, i) => v.map((c, d) => c + fr[i][d]))];
  };
  pot.calls = 0;
  return pot;
}

// ---- the GFN TS job (server.py op 'gfnts') -----------------------------------------------------
function gfnts(mol, solvent, emit) {
  const t0 = performance.now();
  const numbers = mol.atoms.map((a) => { const z = Z[a.el]; if (!z) throw new Error(`no element ${a.el}`); return z; });
  const coords = mol.atoms.map((a) => [a.x, a.y, a.z]);
  const opts = { charge: mol.charge | 0, uhf: (mol.mult | 0 || 1) - 1, solvent: solvent || null };
  const partial = mol.bonds.filter((b) => b.order > 0 && b.order < P.partial_hi);
  const held = partial.map((b) => ({ atoms: [b.i, b.j], target: tsLength(numbers[b.i], numbers[b.j]), k: 30 }));
  const c1 = new TB(numbers, { ...opts, method: 'GFN1-xTB' });
  let res, e1, e2;
  try {
    const pot = potential(c1, held);
    let every = 0;
    res = lbfgs(pot, coords, { fmax: 0.03, maxSteps: 300, onFrame: (fr) => { if (every++ % 1 === 0) emit({ type: 'frame', ...fr, coords: fr.coords.map((p) => p.map((c) => +c.toFixed(4))) }); } });
    e1 = c1.compute(res.x).energy;
    res.calls = pot.calls + 1;
  } finally { c1.dispose(); }
  const c2 = new TB(numbers, { ...opts, method: 'GFN2-xTB' });
  try { e2 = c2.compute(res.x).energy; } finally { c2.dispose(); }
  const out = JSON.parse(JSON.stringify(mol));
  res.x.forEach((p, i) => { out.atoms[i].x = p[0]; out.atoms[i].y = p[1]; out.atoms[i].z = p[2]; });
  return {
    molecule: out, converged: res.converged, calls: res.calls, steps: res.steps,
    seconds: +((performance.now() - t0) / 1000).toFixed(3),
    energy_hartree: e2, energy_gfn1: e1, method: 'GFN2-xTB // GFN1-xTB restrained', n_partial: partial.length,
    engine: 'tblite (WebAssembly, in browser)',
    note: `${partial.length} partial bond(s) held at calibrated TS lengths; energy = GFN2 single point · computed in the browser (tblite WebAssembly)`,
  };
}

self.onmessage = async (ev) => {
  const { id, op } = ev.data;
  const emit = (d) => self.postMessage({ id, ...d });
  try {
    await init();
    if (op !== 'gfnts') throw new Error(`browser engine has no op ${op}`);
    const result = gfnts(ev.data.molecule, ev.data.solvent, emit);
    emit({ type: 'done', result });
  } catch (e) {
    emit({ type: 'error', error: String(e?.message || e) });
  }
};
