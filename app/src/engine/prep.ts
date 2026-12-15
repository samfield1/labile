// STUB (lead). W8 replaces this with the RDKit-wasm ports of molecule.py / server.py prep
// endpoints and tsff.minimize. Signatures are fixed: handlers.ts calls exactly these.
import type { MolJSON, Emit } from './types';

const todo = (what: string) => new Error(`not ported yet: ${what} (needs the RDKit wasm build)`);

/** /api/smiles: {smiles, charge?} -> MolJSON (molecule.from_smiles; charge override if given). */
export async function smiles(_body: { smiles: string; charge?: number | null }): Promise<MolJSON> { throw todo('smiles'); }
/** /api/load: {text, fmt, charge?, mult?, title?} -> MolJSON (molecule.loads). */
export async function load(_body: { text: string; fmt?: string; charge?: number | null; mult?: number; title?: string }): Promise<MolJSON> { throw todo('load'); }
/** /api/addh: {molecule} -> MolJSON (Molecule.add_hydrogens). */
export async function addh(_body: { molecule: MolJSON }): Promise<MolJSON> { throw todo('addh'); }
/** /api/fragment: {smiles} -> {molecule, dummy, anchor}. */
export async function fragment(_body: { smiles: string }): Promise<{ molecule: MolJSON; dummy: number; anchor: number }> { throw todo('fragment'); }
/** /api/export fmt mol|sdf: MolToMolBlock(m.to_rdkit()). */
export async function molblock(_mol: MolJSON): Promise<string> { throw todo('mol export'); }
/** job 'ffmin': server.py _run_job('ffmin') result. */
export async function ffmin(_body: { molecule: MolJSON; params?: Record<string, unknown> }, _emit: Emit): Promise<Record<string, unknown>> { throw todo('Minimize'); }
