// Structure preparation and Minimize on the custom RDKit wasm build: the RDKit-dependent endpoints
// of server.py (/api/smiles, /api/load, /api/addh, /api/fragment, /api/export mol|sdf) and the
// 'ffmin' job. Ports of molecule.from_smiles / loads and tsff.minimize (desktop reference); the
// signatures are the ones handlers.ts calls. Charge is explicit: xyz and SMILES take it from the
// caller, mol blocks from their formal charges (a passed charge overrides, as in `loads`).
// The molecules here are float-bond Molecules; integer bond types exist only at the RDKit
// boundary (molecule.toRMol / rdkitGraph).
import { minimize } from './ffmin';
import {
  addHydrogens, copyMol, fragments, fromJSON, fromRMol, fromXyz, toJSON, toRMol, type Mol,
} from './molecule';
import { embed, loadRDKit, molblock as rdMolblock, parse, RDKitError } from './rdkit';
import type { Emit, MolJSON } from './types';

const SEED = 0xc0ffee;
const now = (): number => (typeof performance !== 'undefined' ? performance.now() : Date.now());

/** Python repr() of a str, for error messages that quote the input. */
function pyRepr(s: string): string {
  const q = s.includes("'") && !s.includes('"') ? '"' : "'";
  const body = s.replace(/\\/g, '\\\\').replace(/\n/g, '\\n').replace(/\r/g, '\\r').replace(/\t/g, '\\t');
  return q + (q === "'" ? body.replace(/'/g, "\\'") : body) + q;
}

/** molecule.from_smiles: SMILES to a 3D Molecule via ETKDGv3 (10 conformers, seed 0xC0FFEE) +
 *  MMFF94 (500 iterations), the lowest-energy converged conformer (else the first). Aromatic
 *  rings come out Kekulized (1/2), as the reference. Multi-fragment SMILES are spread apart
 *  along x with 3.5 A between fragments. Title = the SMILES. RDKit must be loaded. */
export function fromSmiles(smi: string, nConfs = 10, seed = SEED): Mol {
  let r;
  try {
    r = embed({ smiles: smi }, {
      addHs: true, numConfs: nConfs, randomSeed: seed, etkdg: 'v3', optimize: 'mmff', maxIters: 500, kekulize: true,
    });
  } catch (e) {
    if (e instanceof RDKitError && e.message.startsWith('RDKit could not parse SMILES')) {
      throw new Error(`RDKit could not parse SMILES: ${pyRepr(smi)}`);
    }
    throw e;
  }
  const mol = fromRMol(r.mol, r.mol.coords, smi);
  const frags = fragments(mol);
  if (frags.length > 1) {
    let offset = 0;
    for (const comp of frags) {
      const c = comp.map((k) => mol.coords[k].slice());
      const mean = [0, 1, 2].map((q) => c.reduce((s, p) => s + p[q], 0) / c.length);
      for (const p of c) for (let q = 0; q < 3; q++) p[q] -= mean[q];
      let span = 0;
      if (comp.length > 1) {
        const xs = c.map((p) => p[0]);
        span = Math.max(...xs) - Math.min(...xs);
      }
      for (const p of c) p[0] += offset + span / 2;
      comp.forEach((k, idx) => (mol.coords[k] = c[idx]));
      offset += span + 3.5;
    }
  }
  return mol;
}

/** molecule.loads. Charge comes from the file only where the file has it; a passed charge
 *  overrides. mol/sdf/mol2/pdb inputs without a 3D conformer are embedded (ETKDG seed 0xC0FFEE,
 *  then MMFF94, 200 iterations). `mult` defaults to 1 and, as in the reference, a passed 0 means
 *  "use the radical count of the file". */
export function loads(text: string, fmtIn: string, opts: { charge?: number | null; mult?: number; title?: string } = {}): Mol {
  const { charge = null, mult = 1, title = '' } = opts;
  const fmt = fmtIn.toLowerCase();
  if (fmt === 'xyz') return fromXyz(text, { charge: charge || 0, mult });
  if (fmt === 'cdxml') {
    let p;
    try {
      p = parse(text, 'cdxml', { removeHs: false });
    } catch (e) {
      if (e instanceof RDKitError && /no readable fragment/.test(e.message)) throw new Error('no readable fragment in CDXML');
      throw e;
    }
    if (!p.combined.smiles) throw new Error('RDKit could not write SMILES for the CDXML fragments');
    const mol = fromSmiles(p.combined.smiles);
    if (charge !== null) mol.charge = charge;
    return mol;
  }
  if (fmt === 'smi' || fmt === 'smiles') return fromSmiles(text.trim().split(/\s+/)[0]);
  if (fmt !== 'mol' && fmt !== 'sdf' && fmt !== 'mdl' && fmt !== 'mol2' && fmt !== 'pdb') {
    throw new Error(`unsupported format ${pyRepr(fmt)}`);
  }
  const kind = fmt === 'mol2' ? 'mol2' : fmt === 'pdb' ? 'pdb' : 'molblock';
  let p;
  try {
    p = parse(text, kind, { removeHs: false, sanitize: true, kekulize: true });
  } catch (e) {
    if (e instanceof RDKitError) throw new Error(`RDKit could not read the ${fmt} block`);
    throw e;
  }
  let mol: Mol;
  if (!p.has3D || !p.mol.coords) {
    // AddHs, EmbedMolecule(seed 0xC0FFEE), MMFFOptimizeMolecule (200 iterations), then Kekulize.
    const plain = parse(text, kind, { removeHs: false, sanitize: true });
    const r = embed({ atoms: plain.mol.atoms, bonds: plain.mol.bonds }, {
      addHs: true, numConfs: 1, randomSeed: SEED, maxIters: 200, kekulize: true,
    });
    mol = fromRMol(r.mol, r.mol.coords, title);
  } else {
    mol = fromRMol(p.mol, p.mol.coords, title);
  }
  if (charge !== null) mol.charge = charge;
  mol.mult = mult ? mult : mol.mult;
  return mol;
}

// -- the handlers' entry points -----------------------------------------------------------------

/** /api/smiles: {smiles, charge?} -> MolJSON (molecule.from_smiles; charge override if given). */
export async function smiles(body: { smiles: string; charge?: number | null }): Promise<MolJSON> {
  await loadRDKit();
  const m = fromSmiles(body.smiles);
  if (body.charge !== undefined && body.charge !== null) m.charge = Math.trunc(Number(body.charge));
  return toJSON(m);
}

/** /api/load: {text, fmt, charge?, mult?, title?} -> MolJSON (molecule.loads). */
export async function load(
  body: { text: string; fmt?: string; charge?: number | null; mult?: number; title?: string },
): Promise<MolJSON> {
  await loadRDKit();
  const m = loads(body.text, body.fmt ?? 'xyz', {
    charge: body.charge ?? null, mult: Math.trunc(body.mult ?? 1), title: body.title ?? '',
  });
  return toJSON(m);
}

/** /api/addh: {molecule} -> MolJSON (Molecule.add_hydrogens). */
export async function addh(body: { molecule: MolJSON }): Promise<MolJSON> {
  await loadRDKit();
  return toJSON(addHydrogens(fromJSON(body.molecule)));
}

/** /api/fragment: {smiles} -> {molecule, dummy, anchor}. A 3D fragment with one attachment
 *  point '*' (given, or the first atom written when there is none), the dummy embedded as an H
 *  stand-in (isotope 2) and listed first by `dummy`; `anchor` is the atom it hangs on. */
export async function fragment(body: { smiles: string }): Promise<{ molecule: MolJSON; dummy: number; anchor: number }> {
  await loadRDKit();
  let smi = body.smiles.trim();
  const tryParse = (s: string) => {
    try {
      return parse(s, 'smiles');
    } catch (e) {
      if (e instanceof RDKitError) return null;
      throw e;
    }
  };
  let rd = tryParse(smi);
  if (rd === null) throw new Error(`bad SMILES ${smi}`);
  let dummies = rd.mol.atoms.flatMap((a, k) => (a.z === 0 ? [k] : []));
  if (!dummies.length) { // no attachment point given: attach through the first atom written
    smi = '[*]' + smi;
    rd = tryParse(smi);
    if (rd === null) throw new Error(`cannot attach through the first atom of ${body.smiles}; mark the attachment with *`);
    dummies = rd.mol.atoms.flatMap((a, k) => (a.z === 0 ? [k] : []));
  }
  if (dummies.length !== 1) throw new Error(`${dummies.length} attachment points (*) in ${smi}; use exactly one`);
  const r = embed({ smiles: smi }, { addHs: true, numConfs: 1, randomSeed: SEED, maxIters: 200, dummyToDeuterium: true });
  const d = dummies[0];
  const bond = r.mol.bonds.find((b) => b.i === d || b.j === d);
  if (!bond) throw new Error('the attachment point has no neighbour');
  const anchor = bond.i === d ? bond.j : bond.i;
  return { molecule: toJSON(fromRMol(r.mol, r.mol.coords, '')), dummy: d, anchor };
}

/** /api/export fmt mol|sdf: MolToMolBlock(m.to_rdkit()). The bond orders in the block are the
 *  rounded interop orders (partial bonds below 0.5 dropped), and atoms carry no formal charge. */
export async function molblock(mol: MolJSON): Promise<string> {
  await loadRDKit();
  return rdMolblock(toRMol(fromJSON(mol)));
}

/** job 'ffmin' (server._run_job): Minimize. Partial-bond force field (MMFF94 + calibrated
 *  half-bond lengths + attack angles) on the geometry on screen; on a molecule without partial
 *  bonds it is a plain MMFF clean-up. A force-field geometry, no energy. */
export async function ffmin(body: { molecule: MolJSON; params?: Record<string, unknown> }, _emit: Emit): Promise<Record<string, unknown>> {
  await loadRDKit();
  const t0 = now();
  const m = fromJSON(body.molecule);
  const { coords, info } = minimize(m, m.coords);
  const out = copyMol(m);
  out.coords = coords;
  return {
    molecule: toJSON(out),
    converged: true,
    seconds: Number(((now() - t0) / 1000).toFixed(3)),
    method: info.ff,
    note: 'force-field geometry, no energy (press GFN TS for one)',
  };
}
