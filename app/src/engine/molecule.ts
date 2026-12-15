// The editor's molecule, port of src/labile/molecule.py (desktop reference) on the RDKit wasm
// bindings (engine/rdkit.ts) and the _rdkit_graph of embed.py.
//
// Bond orders are floats throughout (commitment 1). The only places an integer bond type appears
// are `toRMol` and `rdkitGraph`, which are the interop boundary for RDKit operations that need
// valence (adding hydrogens, mol block output, the force field); they round explicitly and say so.
// Charge is explicit and never inferred (fromJSON rejects a molecule without one).
//
// Wire format = types.MolJSON. Internally a `Mol` keeps atomic numbers, coordinates and the bond
// table as an insertion-ordered list of normalised (i < j) float orders, the dict of the Python
// (a later duplicate overwrites the order but keeps the first position, as a dict does).
import { covalentRadius, symbolOf, zOf } from './elements';
import { fmtF } from './molden';
import { addHs, determineBonds, type RAtom, type RBond, type RMol } from './rdkit';
import type { MolJSON } from './types';

/** bonds.PARTIAL_HI: bonds below this order are partial (half) bonds, not part of the chemical graph. */
export const PARTIAL_HI = 0.85;

export interface Mol {
  numbers: number[];
  coords: number[][];
  /** [i, j, order] with i < j, in insertion order, no duplicates */
  bonds: [number, number, number][];
  charge: number;
  mult: number;
  title: string;
}

/** Python round(x, nd) for the wire format (round-half-even only differs on exact binary ties). */
export function round4(x: number): number {
  return Number(x.toFixed(4));
}

// -- bond table (a dict keyed by the sorted pair) -------------------------------------------------

export function normalizeBonds(raw: Iterable<readonly [number, number, number]>): [number, number, number][] {
  const out: [number, number, number][] = [];
  const at = new Map<number, number>();
  for (const [a, b, o] of raw) {
    const i = Math.min(a, b), j = Math.max(a, b);
    const key = i * 4294967296 + j;
    const k = at.get(key);
    if (k === undefined) {
      at.set(key, out.length);
      out.push([i, j, Number(o)]);
    } else {
      out[k][2] = Number(o);
    }
  }
  return out;
}

export function orderOf(m: Mol, i: number, j: number): number {
  const a = Math.min(i, j), b = Math.max(i, j);
  for (const [x, y, o] of m.bonds) if (x === a && y === b) return o;
  return 0;
}

export function copyMol(m: Mol): Mol {
  return {
    numbers: m.numbers.slice(), coords: m.coords.map((c) => c.slice()),
    bonds: m.bonds.map((b) => [b[0], b[1], b[2]] as [number, number, number]),
    charge: m.charge, mult: m.mult, title: m.title,
  };
}

// -- wire format ----------------------------------------------------------------------------------

/** Molecule.from_json. Charge is required and never inferred. */
export function fromJSON(d: Omit<MolJSON, 'mult'> & { mult?: number }): Mol {
  const atoms = d.atoms ?? [];
  const numbers = atoms.map((a) => zOf(a.el));
  const coords = atoms.map((a) => [Number(a.x), Number(a.y), Number(a.z)]);
  const raw = (d.bonds ?? []).map((b) => [Math.trunc(Number(b.i)), Math.trunc(Number(b.j)), Number(b.order)] as [number, number, number]);
  if (d.charge === undefined || d.charge === null) throw new Error('charge is required and is never inferred');
  return {
    numbers, coords, bonds: normalizeBonds(raw), charge: Math.trunc(Number(d.charge)),
    mult: Math.trunc(Number(d.mult ?? 1)), title: d.title ?? '',
  };
}

/** Molecule.to_json: bond orders rounded to 4 dp, i < j. */
export function toJSON(m: Mol): MolJSON {
  return {
    atoms: m.numbers.map((z, k) => ({ el: symbolOf(z), x: m.coords[k][0], y: m.coords[k][1], z: m.coords[k][2] })),
    bonds: m.bonds.map(([i, j, o]) => ({ i, j, order: round4(o) })),
    charge: m.charge,
    mult: m.mult,
    title: m.title,
  };
}

// -- xyz ------------------------------------------------------------------------------------------

/** Molecule.to_xyz: `{s:<2} {x:14.8f} {y:14.8f} {z:14.8f}`. */
export function toXyz(m: Mol, comment?: string): string {
  const lines = [String(m.numbers.length), comment ?? m.title];
  m.numbers.forEach((z, k) => {
    const c = m.coords[k];
    lines.push(`${symbolOf(z).padEnd(2)} ${fmtF(c[0], 14, 8)} ${fmtF(c[1], 14, 8)} ${fmtF(c[2], 14, 8)}`);
  });
  return lines.join('\n') + '\n';
}

/** Molecule.from_xyz. Charge and multiplicity come from the caller (an xyz file has neither). */
export function fromXyz(text: string, opts: { charge?: number; mult?: number; perceive?: boolean } = {}): Mol {
  const { charge = 0, mult = 1, perceive = true } = opts;
  const lines = text.replace(/^\n+|\n+$/g, '').split(/\r\n|\r|\n/);
  const n = parseInt(lines[0].trim().split(/\s+/)[0], 10);
  if (!Number.isFinite(n)) throw new Error(`invalid literal for int() with base 10: '${lines[0].trim().split(/\s+/)[0]}'`);
  const title = lines.length > 1 ? lines[1].trim() : '';
  const numbers: number[] = [];
  const coords: number[][] = [];
  for (const line of lines.slice(2, 2 + n)) {
    const p = line.trim().split(/\s+/);
    numbers.push(/^\d+$/.test(p[0]) ? parseInt(p[0], 10) : zOf(p[0]));
    const c = p.slice(1, 4).map(Number);
    if (c.length < 3 || c.some((v) => !Number.isFinite(v))) throw new Error(`could not convert string to float: '${p.slice(1, 4).join(' ')}'`);
    coords.push(c);
  }
  const mol: Mol = { numbers, coords, bonds: [], charge, mult, title };
  if (perceive) perceiveBonds(mol);
  return mol;
}

// -- perception and fragments ---------------------------------------------------------------------

/** Molecule.perceive_bonds: connectivity from covalent radii (d < tolerance * (ri + rj) and
 *  d > 0.4 A), then integer-ish orders from RDKit DetermineBonds if it can (otherwise the
 *  connectivity with order 1 stays). Orders here are a starting guess for the drawing, not a
 *  result; the authoritative float orders come from a calculation (Wiberg). Needs RDKit loaded
 *  when `orders` is true. */
export function perceiveBonds(m: Mol, tolerance = 1.2, orders = true): void {
  const n = m.numbers.length;
  const r = m.numbers.map((z) => covalentRadius(z));
  const bonds: [number, number, number][] = [];
  for (let i = 0; i < n; i++) {
    for (let j = i + 1; j < n; j++) {
      const d = Math.hypot(m.coords[i][0] - m.coords[j][0], m.coords[i][1] - m.coords[j][1], m.coords[i][2] - m.coords[j][2]);
      if (d < tolerance * (r[i] + r[j]) && d > 0.4) bonds.push([i, j, 1.0]);
    }
  }
  m.bonds = bonds;
  if (!orders) return;
  try {
    const perceived = determineBonds(m.numbers, m.coords, m.charge);
    if (perceived.length) m.bonds = normalizeBonds(perceived.map((b) => [b.i, b.j, b.type] as [number, number, number]));
  } catch {
    // RDKit raises on odd valences and charges it cannot satisfy; keep the connectivity (as the reference)
  }
}

/** Molecule.fragments: connected components over bonds with order >= minOrder, each sorted,
 *  ordered by their lowest atom. */
export function fragments(m: Mol, minOrder = 0.5): number[][] {
  const n = m.numbers.length;
  const adj: number[][] = Array.from({ length: n }, () => []);
  for (const [i, j, o] of m.bonds) {
    if (o >= minOrder) {
      adj[i].push(j);
      adj[j].push(i);
    }
  }
  const seen = new Array<boolean>(n).fill(false);
  const out: number[][] = [];
  for (let s = 0; s < n; s++) {
    if (seen[s]) continue;
    const stack = [s];
    const comp: number[] = [];
    seen[s] = true;
    while (stack.length) {
      const a = stack.pop()!;
      comp.push(a);
      for (const b of adj[a]) {
        if (!seen[b]) {
          seen[b] = true;
          stack.push(b);
        }
      }
    }
    out.push(comp.sort((a, b) => a - b));
  }
  return out;
}

// -- RDKit interop --------------------------------------------------------------------------------

/** Molecule.to_rdkit as an RMol with integer bond types. INTEROP ONLY.
 *
 *  Partial bonds (< 0.5) are dropped; the others are rounded explicitly: 1.25 <= o < 1.75 is
 *  aromatic (1.5), otherwise single for o < 1.75, double for 1.75 <= o <= 2.5 and triple above
 *  (the reference's `round(o)` rounds half to even, so exactly 2.5 stays double). Atoms are
 *  NoImplicit and carry no formal charge, as in the reference. Use only for operations that need
 *  valence; never feed the result back as the bond table. */
export function toRMol(m: Mol): RMol {
  const atoms: RAtom[] = m.numbers.map((z) => ({ z, noImplicit: true }));
  const bonds: RBond[] = [];
  for (const [i, j, o] of m.bonds) {
    if (o < 0.5) continue;
    let type: number;
    if (o >= 1.25 && o < 1.75) type = 1.5;
    else if (o < 1.75) type = 1;
    else type = o > 2.5 ? 3 : 2;
    bonds.push({ i, j, type });
  }
  return { atoms, bonds, coords: m.coords.map((c) => c.slice()) };
}

/** Molecule.from_rdkit: bond type as a double (1, 1.5, 2, 3), charge = sum of formal charges,
 *  multiplicity = radical electrons + 1. `coords` are those of the conformer to use. */
export function fromRMol(rm: RMol, coords: number[][] | undefined = rm.coords, title = ''): Mol {
  if (!coords) throw new Error('molecule has no conformer');
  return {
    numbers: rm.atoms.map((a) => a.z),
    coords: coords.map((c) => c.slice()),
    bonds: normalizeBonds(rm.bonds.map((b) => [b.i, b.j, b.type] as [number, number, number])),
    charge: rm.atoms.reduce((s, a) => s + (a.chg ?? 0), 0),
    mult: rm.atoms.reduce((s, a) => s + (a.rad ?? 0), 0) + 1,
    title,
  };
}

/** Molecule.add_hydrogens: saturate open valences with H placed by RDKit (AddHs, addCoords).
 *  Keeps the existing coordinates, appends the new H atoms (bonded 1.0 to their heavy atom).
 *  The valence comes from the rounded graph of `toRMol` with implicit Hs allowed, so this is an
 *  interop-boundary operation, not a statement about the float bond orders. Needs RDKit loaded. */
export function addHydrogens(m: Mol): Mol {
  const rd = toRMol(m);
  for (const a of rd.atoms) delete a.noImplicit; // SetNoImplicit(False)
  const rdh = addHs(rd, { sanitize: 'fallback' });
  const out = copyMol(m);
  const n0 = m.numbers.length;
  for (let idx = n0; idx < rdh.atoms.length; idx++) {
    const b = rdh.bonds.find((x) => x.i === idx || x.j === idx);
    if (!b) throw new Error('added hydrogen has no heavy atom');
    const heavy = b.i === idx ? b.j : b.i;
    out.numbers.push(1);
    out.coords.push(rdh.coords![idx].slice());
    out.bonds.push([heavy, idx, 1.0]); // heavy < idx: the H is appended after every existing atom
  }
  return out;
}

/** Bonds of the kept graph that lie on a cycle (= RDKit FastFindRings ring-bond membership),
 *  found as the non-bridge edges: an iterative DFS with low-links. Keys are `i,j` with i < j. */
function ringBonds(n: number, kept: readonly [number, number][]): Set<string> {
  const adj: [number, number][][] = Array.from({ length: n }, () => []); // [neighbour, edge id]
  kept.forEach(([i, j], e) => {
    adj[i].push([j, e]);
    adj[j].push([i, e]);
  });
  const disc = new Array<number>(n).fill(-1);
  const low = new Array<number>(n).fill(0);
  const bridge = new Array<boolean>(kept.length).fill(false);
  let t = 0;
  for (let s = 0; s < n; s++) {
    if (disc[s] !== -1) continue;
    const stack: { v: number; pe: number; k: number }[] = [{ v: s, pe: -1, k: 0 }];
    disc[s] = low[s] = t++;
    while (stack.length) {
      const f = stack[stack.length - 1];
      if (f.k < adj[f.v].length) {
        const [w, e] = adj[f.v][f.k++];
        if (e === f.pe) continue;
        if (disc[w] === -1) {
          disc[w] = low[w] = t++;
          stack.push({ v: w, pe: e, k: 0 });
        } else low[f.v] = Math.min(low[f.v], disc[w]);
      } else {
        stack.pop();
        if (stack.length) {
          const p = stack[stack.length - 1];
          low[p.v] = Math.min(low[p.v], low[f.v]);
          if (low[f.v] > disc[p.v]) bridge[f.pe] = true;
        }
      }
    }
  }
  const out = new Set<string>();
  kept.forEach(([i, j], e) => {
    if (!bridge[e]) out.add(`${i},${j}`);
  });
  return out;
}

/** embed._rdkit_graph as an RMol (no coordinates; the force field binding takes them separately
 *  and performs the sanitise-with-fallback with its sanitize: 'partial').
 *
 *  RDKit mol over the non-partial bonds (order >= PARTIAL_HI), with orders rounded for the
 *  force field's typing and ETKDG hybridisation only (INTEROP; the drawn float orders are
 *  untouched). A drawn 1.5 is aromatic only on a ring bond (benzene drawn as 1.5s). Off a ring,
 *  e.g. the central bond of a Diels-Alder diene in the TS, RDKit refuses aromatic flags, so 1.5
 *  bonds become a greedy Kekule pattern (double where neither atom already has one): same sp2
 *  geometry. kekule=true does that for every 1.5 bond. Formal charges are added so that
 *  sanitisation accepts 4-valent N (+1) and terminal O with total order < 1.5 (-1). */
export function rdkitGraph(m: Mol, kekule = false): RMol {
  const n = m.numbers.length;
  const kept = m.bonds.filter((b) => b[2] >= PARTIAL_HI);
  const ring = ringBonds(n, kept.map(([i, j]) => [i, j] as [number, number]));
  const hasDouble = new Set<number>();
  for (const [i, j, o] of kept) {
    if (o >= 1.75) {
      hasDouble.add(i);
      hasDouble.add(j);
    }
  }
  const atoms: RAtom[] = m.numbers.map((z) => ({ z, noImplicit: true }));
  const bonds: RBond[] = [];
  // sorted(kept): by (i, j) (keys are unique, so the order is total)
  const ordered = kept.slice().sort((a, b) => a[0] - b[0] || a[1] - b[1]);
  for (const [i, j, o] of ordered) {
    let type: number;
    if (o >= 1.25 && o < 1.75) {
      if (!kekule && ring.has(`${i},${j}`)) type = 1.5;
      else if (!hasDouble.has(i) && !hasDouble.has(j)) {
        type = 2;
        hasDouble.add(i);
        hasDouble.add(j);
      } else type = 1;
    } else if (o >= 2.5) type = 3;
    else if (o >= 1.75) type = 2;
    else type = 1;
    bonds.push({ i, j, type });
  }
  const val = new Array<number>(n).fill(0);
  const deg = new Array<number>(n).fill(0);
  for (const b of bonds) {
    val[b.i] += b.type;
    val[b.j] += b.type;
    deg[b.i]++;
    deg[b.j]++;
  }
  for (let a = 0; a < n; a++) {
    if (m.numbers[a] === 7 && val[a] >= 3.99) atoms[a].chg = 1;
    if (m.numbers[a] === 8 && deg[a] === 1 && val[a] < 1.5) atoms[a].chg = -1;
  }
  return { atoms, bonds };
}
