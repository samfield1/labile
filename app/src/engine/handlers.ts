// The endpoint table: server.py in TypeScript. The UI calls `post(path, body)` and `job(op, body)`
// (src/api.ts); the worker (src/worker/compute.worker.ts) lands here. Every response has the
// server's fields, rounding included; an error is an Error with the server's message text (the
// server answered {"error": ...}, which the UI showed the same way).
//
// Orbital state lives in one Session per client id (body.client), as server.SESSIONS did.
// RDKit-dependent paths (smiles, load, addh, fragment, mol/sdf export, ffmin) live in prep.ts and
// are imported lazily, so a worker that only draws orbitals never loads RDKit.
//
// Level of theory: every energy-bearing response carries `method` (TBResult.method, with the
// ALPB solvent suffix). Charge is explicit: a molecule without one is rejected, never guessed.

import { symbolOf, zOf } from './elements';
import { gfnts } from './gfnts';
import { iboLabel } from './ibo';
import { isosurfaces } from './isosurface';
import { fmtF, writeMolden } from './molden';
import { atomContributions, orbitalTable, Session } from './session';
import { levelOf } from './shells';
import { bondOrders, loadTblite, npRound, singlepoint, summary } from './tblite';
import type { Emit, Method, MolJSON } from './types';

const prep = () => import('./prep');

const SESSIONS = new Map<string, Session>();

/** Forget every session (tests). */
export function resetSessions(): void {
  SESSIONS.clear();
}

/** The session for a client id (server._session). */
export function sessionFor(cid?: string | null): Session {
  const id = cid || 'default';
  let s = SESSIONS.get(id);
  if (!s) {
    s = new Session();
    SESSIONS.set(id, s);
  }
  return s;
}

/** server._mol: Molecule.from_json validation. Charge is required and never inferred. */
export function parseMol(d: any): MolJSON {
  try {
    if (!d || typeof d !== 'object') throw new Error('molecule must be an object');
    if (d.charge === undefined || d.charge === null) throw new Error('charge is required and is never inferred');
    const atoms = (d.atoms ?? []).map((a: any) => {
      zOf(a.el); // unknown element -> error
      const x = Number(a.x), y = Number(a.y), z = Number(a.z);
      if (![x, y, z].every(Number.isFinite)) throw new Error('atom coordinates must be numbers');
      return { el: a.el as string, x, y, z };
    });
    const n = atoms.length;
    const bonds = (d.bonds ?? []).map((b: any) => {
      const i = Math.trunc(Number(b.i)), j = Math.trunc(Number(b.j));
      if (!(i >= 0 && i < n && j >= 0 && j < n)) throw new Error(`bond ${i}-${j} refers to a missing atom`);
      return { i, j, order: Number(b.order) }; // bond orders are floats (commitment 1)
    });
    return { atoms, bonds, charge: Math.trunc(Number(d.charge)), mult: Math.trunc(Number(d.mult ?? 1)), title: d.title ?? '' };
  } catch (e: any) {
    throw new Error(`bad molecule: ${e?.message ?? e}`);
  }
}

/** Molecule.to_xyz: `{s:<2} {x:14.8f} {y:14.8f} {z:14.8f}`. */
export function toXyz(m: MolJSON, comment?: string): string {
  const lines = [String(m.atoms.length), comment ?? m.title ?? ''];
  for (const a of m.atoms) {
    lines.push(`${symbolOf(zOf(a.el)).padEnd(2)} ${fmtF(a.x, 14, 8)} ${fmtF(a.y, 14, 8)} ${fmtF(a.z, 14, 8)}`);
  }
  return lines.join('\n') + '\n';
}

const now = (): number => (typeof performance !== 'undefined' ? performance.now() : Date.now());
const method = (b: any): Method => (b.method ?? 'GFN1-xTB') as Method;

/** Compute unless `recompute` is false and a result exists (the endpoints' shared preamble). */
function ensure(s: Session, m: MolJSON, body: any): void {
  if ((body.recompute ?? true) || s.result === null) s.compute(m, method(body), body.solvent ?? null);
}

type Handler = (body: any) => Promise<any> | any;

const routes: Record<string, Handler> = {
  '/api/health': () => ({ ok: true, methods: ['GFN1-xTB', 'GFN2-xTB', 'IPEA1-xTB'] }),

  // -- molecule I/O (RDKit side) ---------------------------------------------------------------
  '/api/smiles': async (b) => (await prep()).smiles({ smiles: b.smiles, charge: b.charge ?? null }),
  '/api/load': async (b) =>
    (await prep()).load({ text: b.text, fmt: b.fmt ?? 'xyz', charge: b.charge ?? null, mult: Math.trunc(b.mult ?? 1), title: b.title ?? '' }),
  '/api/addh': async (b) => (await prep()).addh({ molecule: parseMol(b.molecule) }),
  '/api/fragment': async (b) => (await prep()).fragment({ smiles: b.smiles }),

  '/api/export': async (b) => {
    const m = parseMol(b.molecule);
    const fmt = b.fmt ?? 'xyz';
    if (fmt === 'xyz') return toXyz(m);
    if (fmt === 'mol' || fmt === 'sdf') return (await prep()).molblock(m);
    if (fmt === 'molden') {
      await loadTblite();
      const meth = method(b);
      const r = singlepoint(m, meth);
      const numbers = m.atoms.map((a) => zOf(a.el));
      // levelOf(IPEA1) = 0: writeMolden raises the reference's "orbitals can't be drawn" error
      return writeMolden(numbers, m.atoms.map((a) => [a.x, a.y, a.z]), r.coefficients, r.orbitalEnergies, r.occupations, levelOf(meth), `labile ${r.method}`);
    }
    throw new Error(`unknown export format ${fmt}`);
  },

  // -- single point and orbitals -----------------------------------------------------------------
  '/api/singlepoint': async (b) => {
    await loadTblite();
    const m = parseMol(b.molecule);
    const s = sessionFor(b.client);
    const t0 = now();
    const r = s.compute(m, method(b), b.solvent ?? null);
    const out: Record<string, any> = { ...summary(r) };
    out.seconds = npRound((now() - t0) / 1000, 4);
    out.wbo = bondOrders(r, 0.1).map(([i, j, o]) => ({ i, j, order: npRound(o, 3) }));
    out.orbitals = orbitalTable(r, b.window ?? 8);
    out.tracked = Object.fromEntries([...s.tracked.entries()].map(([k, t]) => [k, { index: t.index, overlap: npRound(t.overlap, 3) }]));
    out.gradient_norm = Math.sqrt(r.gradient.reduce((p, g) => p + g * g, 0));
    return out;
  },

  '/api/orbital': async (b) => {
    await loadTblite();
    const m = parseMol(b.molecule);
    const s = sessionFor(b.client);
    ensure(s, m, b);
    const label: string = b.label ?? 'HOMO';
    const t = s.resolve(label);
    const numbers = m.atoms.map((a) => zOf(a.el));
    const coords = m.atoms.map((a) => [a.x, a.y, a.z]);
    const meshes: Record<string, any> = isosurfaces(numbers, coords, t.coeffs, s.level, {
      iso: Number(b.iso ?? 0.05),
      spacing: Number(b.spacing ?? 0.3),
      maxPoints: Math.trunc(b.max_points ?? 72),
    });
    const r = s.result!;
    Object.assign(meshes, { label, index: t.index, overlap: npRound(t.overlap, 3), method: r.method, ...s.orbitalInfo(label, t) });
    const up = label.toUpperCase();
    if (!(up.startsWith('IBO') || up.startsWith('ANTI:'))) meshes.atom_share = atomContributions(r, numbers, t.index, s.level);
    return meshes;
  },

  '/api/bond_orbitals': async (b) => {
    await loadTblite();
    const m = parseMol(b.molecule);
    const atoms: number[] = (b.atoms ?? []).map((a: any) => Math.trunc(Number(a)));
    if (atoms.length !== 1 && atoms.length !== 2) throw new Error('select one atom or one bond (two atoms)');
    const s = sessionFor(b.client);
    ensure(s, m, b);
    return {
      orbitals: s.bondOrbitals(atoms),
      method: s.result!.method,
      note: `IBOs on ${s.result!.method} (IAO = orthogonalised minimal basis); antibonds are the orthogonal two-hybrid combination (NBO construction); energies are Fock diagonals.`,
    };
  },

  '/api/donor_acceptor': (b) => {
    const s = sessionFor(b.client);
    if (s.result === null) throw new Error('no calculation yet');
    return s.donorAcceptor(b.donor, b.acceptor);
  },

  '/api/ibos': async (b) => {
    await loadTblite();
    const m = parseMol(b.molecule);
    const s = sessionFor(b.client);
    ensure(s, m, b);
    const ib = s.ibos();
    const symbols = m.atoms.map((a) => symbolOf(zOf(a.el)));
    const nat = ib.q.m;
    const out = [];
    for (let k = 0; k < ib.q.n; k++) {
      const q = Array.from(ib.q.a.subarray(k * nat, (k + 1) * nat));
      const qs = q.reduce((p, v) => p + v, 0);
      const cen = (['x', 'y', 'z'] as const).map((ax) => npRound(q.reduce((p, v, a) => p + v * m.atoms[a][ax], 0) / qs, 3));
      const top = q.map((_, i) => i).sort((a, c) => q[c] - q[a] || a - c).slice(0, 3);
      out.push({ index: k, label: iboLabel(q, symbols), centroid: cen, top: top.map((a) => [a, npRound(q[a], 3)]) });
    }
    return { ibos: out, method: s.result!.method };
  },

  '/api/untrack': (b) => {
    const s = sessionFor(b.client);
    if (b.label) s.tracked.delete(b.label);
    else s.tracked.clear();
    return { ok: true };
  },
};

/** The server's POST endpoints. Resolves to the JSON body (a string for /api/export). */
export async function handlePost(path: string, body: any): Promise<any> {
  const h = routes[path];
  if (!h) throw new Error(`not found: ${path}`);
  return h(body ?? {});
}

/** server._run_job for the two jobs that survive: 'gfnts' (GFN TS) and 'ffmin' (Minimize). Progress
 *  frames go to `emit`; the result carries `seconds_total` like the websocket handler added. */
export async function runJob(op: string, body: any, emit: Emit): Promise<any> {
  const t0 = now();
  const m = parseMol(body.molecule);
  let res: Record<string, any>;
  if (op === 'gfnts') {
    await loadTblite();
    res = gfnts(m, body.solvent ?? null, emit, { restraints: body.restraints ?? [], streamEvery: body.params?.stream_every });
  } else if (op === 'ffmin') {
    res = await (await prep()).ffmin({ molecule: m, params: body.params ?? {} }, emit);
  } else {
    throw new Error(`unknown op ${op}`);
  }
  res.seconds_total = npRound((now() - t0) / 1000, 3);
  return res;
}
