// Typed wrapper over the custom RDKit MinimalLib build (tools/rdkit-wasm, vendor/rdkit): RDKit
// 2026.09.3 with the labile_* bindings for ETKDG embedding, MMFF94/UFF with constraints, AddHs
// with coordinates, DetermineBonds, parsers (SMILES, mol block, mol2, pdb, CDXML) and mol block
// output. The wasm functions take and return JSON strings; this file is the only place that
// touches them. No chemistry decisions live here or in the C++ (graph building rules and which
// constraints to add belong to engine/molecule.ts, prep.ts and ffmin.ts).
//
// Errors: the wasm side never throws; it returns {"error": "..."} and these wrappers throw an
// RDKitError. Call `await loadRDKit()` once (singleton), then the functions below are synchronous.
//
// Commitment 1: a bond order is a float. RMol bond `type` is a double exactly as RDKit's
// GetBondTypeAsDouble reports it (1, 1.5, 2, 3); the interchange accepts only those four values
// because RDKit does. Partial bonds never go in: they are drawn-graph objects, dropped before here.
import create from '../vendor/rdkit/RDKit_minimal.mjs';
import type { MainModule } from '../vendor/rdkit/RDKit_minimal.mjs';

export type RDKitModule = MainModule;

export class RDKitError extends Error {
  constructor(message: string) {
    super(message);
    this.name = 'RDKitError';
  }
}

// -- interchange types ---------------------------------------------------------------------------

export interface RAtom {
  z: number;
  /** formal charge */
  chg?: number;
  /** radical electrons */
  rad?: number;
  iso?: number;
  /** RDKit NoImplicit: true = never add implicit Hs to this atom */
  noImplicit?: boolean;
  /** explicit H count (NumExplicitHs), as in a bracket atom [NH3+] */
  nH?: number;
  /** RDKit ChiralType int (0 unspecified, 1 CW, 2 CCW, 3 other) */
  chi?: number;
}

export interface RBond {
  i: number;
  j: number;
  /** 1, 1.5 (aromatic), 2 or 3 */
  type: number;
  /** RDKit BondStereo int and its stereo atoms (carry SMILES double bond stereo through a round trip) */
  st?: number;
  sa?: [number, number];
}

export interface RMol {
  atoms: RAtom[];
  bonds: RBond[];
  /** Angstrom, one row per atom */
  coords?: number[][];
}

// -- loading -------------------------------------------------------------------------------------

let loading: Promise<RDKitModule> | null = null;
let inst: RDKitModule | null = null;

/** Load the wasm module once; later calls return the same promise. */
export function loadRDKit(): Promise<RDKitModule> {
  loading ??= (create() as Promise<RDKitModule>).then((m) => (inst = m));
  return loading;
}

function rd(): RDKitModule {
  if (!inst) throw new RDKitError('RDKit is not loaded: await loadRDKit() first');
  return inst;
}

function unwrap<T>(s: string): T {
  const v = JSON.parse(s) as T & { error?: string };
  if (v && typeof v === 'object' && typeof (v as { error?: unknown }).error === 'string') {
    throw new RDKitError((v as { error: string }).error);
  }
  return v;
}

/** "2026.09.3" and the extension version, e.g. "RDKit 2026.09.3; labile-ext 1". */
export function rdkitVersion(): string {
  return rd().labile_version();
}

// -- parse ---------------------------------------------------------------------------------------

export type ParseFormat = 'smiles' | 'molblock' | 'mol2' | 'pdb' | 'cdxml';

export interface ParseOptions {
  /** default true */
  sanitize?: boolean;
  /** default true for smiles (as Chem.MolFromSmiles), false for the file formats (as the Python loaders) */
  removeHs?: boolean;
  /** Chem.Kekulize(mol, clearAromaticFlags=False) before output; default false */
  kekulize?: boolean;
}

export interface Parsed {
  mol: RMol;
  /** a conformer was read and it is flagged 3D */
  has3D: boolean;
  formalCharge: number;
  numRadicals: number;
  /** canonical SMILES when RDKit can write one */
  smiles?: string;
}

export interface ParsedCdxml {
  /** one entry per fragment, in file order */
  fragments: Parsed[];
  /** all fragments in one molecule (Chem.CombineMols), as molecule.loads does before MolToSmiles */
  combined: Parsed;
}

export function parse(text: string, fmt: Exclude<ParseFormat, 'cdxml'>, opts?: ParseOptions): Parsed;
export function parse(text: string, fmt: 'cdxml', opts?: ParseOptions): ParsedCdxml;
export function parse(text: string, fmt: ParseFormat, opts: ParseOptions = {}): Parsed | ParsedCdxml {
  return unwrap(rd().labile_parse(text, fmt, JSON.stringify(opts)));
}

// -- embed ---------------------------------------------------------------------------------------

export interface EmbedOptions {
  /** AddHs (no coordinates) after sanitising; default true */
  addHs?: boolean;
  /** 1 = EmbedMolecule, > 1 = EmbedMultipleConfs; default 1 */
  numConfs?: number;
  /** default -1 (random); the Python uses 0xC0FFEE */
  randomSeed?: number;
  /** default "v3". "v3" is what AllChem.ETKDGv3() and the keyword defaults of EmbedMolecule are. */
  etkdg?: 'v3' | 'v4' | 'v2' | 'srv3' | 'kdg';
  /** MMFF94 optimisation of every conformer (nonBondedThresh 100, ignoreInterfrag true as the Python
   *  wrapper defaults); default "mmff" */
  optimize?: 'mmff' | 'none';
  /** MMFF max iterations; default 200 (the Python wrapper default) */
  maxIters?: number;
  /** SanitizeMol the input (default true); false: UpdatePropertyCache(strict=False) + FastFindRings */
  sanitize?: boolean;
  /** after AddHs, atomic number 0 atoms become H with isotope 2 (server.py /api/fragment) */
  dummyToDeuterium?: boolean;
  /** Chem.Kekulize(clearAromaticFlags=False) on the output */
  kekulize?: boolean;
}

export interface Conformer {
  id: number;
  coords: number[][];
  /** MMFF94 kcal/mol after optimisation; null when MMFF could not type the molecule */
  energy: number | null;
  /** MMFFOptimizeMolecule(Confs) flag: 0 converged, 1 not converged, -1 untyped / not optimised */
  status: number;
}

export interface EmbedResult {
  /** molecule with Hs; coords are those of conformer `best` */
  mol: RMol;
  /** "untyped": MMFF could not type it and the ETKDG coordinates are kept (the Python catches this) */
  mmff: 'ok' | 'untyped' | 'none';
  /** lowest-energy converged conformer, else the first (the selection from_smiles makes) */
  best: number;
  confs: Conformer[];
}

/** ETKDG embedding of an RMol (coordinates in the input are ignored) or of a SMILES string. */
export function embed(input: RMol | { smiles: string }, opts: EmbedOptions = {}): EmbedResult {
  return unwrap(rd().labile_embed(JSON.stringify(input), JSON.stringify(opts)));
}

// -- add hydrogens -------------------------------------------------------------------------------

export interface AddHsOptions {
  /** "fallback" (default): SanitizeMol, on failure UpdatePropertyCache(strict=False); "full": raise; "none" */
  sanitize?: 'full' | 'fallback' | 'none';
  /** also set the aromatic flag on atoms of 1.5 bonds; default false (as molecule.to_rdkit) */
  aromaticFlags?: boolean;
}

/** Chem.AddHs(mol, addCoords=True) on an RMol with coordinates. New H atoms follow the existing
 *  atoms, each bonded to its heavy atom; existing coordinates are kept. */
export function addHs(mol: RMol, opts: AddHsOptions = {}): RMol {
  return unwrap(rd().labile_add_hs(JSON.stringify(mol), JSON.stringify(opts)));
}

// -- determine bonds -----------------------------------------------------------------------------

/** rdDetermineBonds.DetermineBonds(mol, charge=charge) on atomic numbers and coordinates. */
export function determineBonds(numbers: ArrayLike<number>, coords: number[][], charge: number): RBond[] {
  const r = unwrap<{ bonds: RBond[] }>(
    rd().labile_determine_bonds(JSON.stringify(Array.from(numbers)), JSON.stringify(coords), charge),
  );
  return r.bonds;
}

// -- force field ---------------------------------------------------------------------------------

export interface DistanceConstraint {
  kind: 'distance';
  i: number;
  j: number;
  /** true: min/max are offsets from the current distance */
  relative: boolean;
  min: number;
  max: number;
  /** force constant, kcal/mol/A^2 */
  k: number;
}

export interface AngleConstraint {
  kind: 'angle';
  /** the angle i - j - k_atom with j at the centre, degrees */
  i: number;
  j: number;
  k_atom: number;
  relative: boolean;
  min: number;
  max: number;
  /** force constant, kcal/mol/rad^2 */
  k: number;
}

export type Constraint = DistanceConstraint | AngleConstraint;

export interface FFOptions {
  /** "partial" (default): SanitizeMol(ALL ^ PROPERTIES) falling back to UpdatePropertyCache + FastFindRings,
   *  then UpdatePropertyCache(strict=False) (embed._rdkit_graph + tsff._graph); "none"; "full" */
  sanitize?: 'partial' | 'none' | 'full';
  /** default "auto": MMFF94 if the molecule types, else UFF */
  forcefield?: 'auto' | 'mmff' | 'uff';
  /** default false */
  ignoreInterfragInteractions?: boolean;
  /** Minimize(maxIts); default 2000 */
  maxIters?: number;
  constraints?: Constraint[];
  aromaticFlags?: boolean;
}

export interface FFResult {
  coords: number[][];
  ff: 'MMFF94' | 'UFF';
  /** Minimize returned 0 */
  converged: boolean;
  /** kcal/mol, in the force field named by `ff` (not comparable across force fields); includes the constraint terms */
  energy: number;
  nConstraints: number;
}

/** Minimise the coordinates in `mol` on MMFF94 (UFF fallback) plus extra distance and angle terms. */
export function ff(mol: RMol, opts: FFOptions = {}): FFResult {
  return unwrap(rd().labile_ff(JSON.stringify(mol), JSON.stringify(opts)));
}

// -- mol block -----------------------------------------------------------------------------------

/** Chem.MolToMolBlock of the molecule (UpdatePropertyCache(strict=False) first). */
export function molblock(mol: RMol): string {
  const s = rd().labile_molblock(JSON.stringify(mol));
  if (s.startsWith('{')) unwrap(s); // an error object; a mol block never starts with '{'
  return s;
}
