// Custom RDKit wasm build vs Python RDKit 2026.09.3 (goldens: tools/goldens/rdkit_goldens.py).
import { beforeAll, describe, expect, it } from 'vitest';
import { golden, maxAbsDiff } from '../helpers/golden';
import {
  addHs, determineBonds, embed, ff, loadRDKit, molblock, parse, rdkitVersion, RDKitError,
  type Constraint, type RMol,
} from '../../app/src/engine/rdkit';

beforeAll(async () => {
  await loadRDKit();
});

const log = (...a: unknown[]) => console.log('[rdkit]', ...a);

describe('rdkit wasm: load', () => {
  it('loads once and reports the RDKit version', async () => {
    expect(await loadRDKit()).toBe(await loadRDKit());
    expect(rdkitVersion()).toMatch(/^RDKit 2026\.09\.3; labile-ext/);
  });
  it('reports errors as exceptions', () => {
    expect(() => parse('C(C', 'smiles')).toThrow(RDKitError);
    expect(() => embed({ atoms: [{ z: 6 }], bonds: [{ i: 0, j: 0, type: 1 }] })).toThrow(/bond/);
    expect(() => ff({ atoms: [{ z: 6 }], bonds: [] }, {})).toThrow(/coords/);
  });
});

describe('labile_ff vs tsff.minimize', () => {
  for (const c of golden<any[]>('rdkit/ff.json')) {
    it(`${c.name}: coordinates to 1e-3 A, energy to 1e-4 kcal/mol (${c.expected.ff})`, () => {
      const r = ff(c.rmol as RMol, c.opts);
      const dx = maxAbsDiff(r.coords, c.expected.coords);
      const de = Math.abs(r.energy - c.expected.energy);
      log(`ff ${c.name}: max|dx| = ${dx.toExponential(2)} A, |dE| = ${de.toExponential(2)} kcal/mol, ${r.ff}, converged ${r.converged}, ${r.nConstraints} constraints`);
      expect(r.ff).toBe(c.expected.ff);
      expect(r.converged).toBe(c.expected.converged);
      expect(r.nConstraints).toBe(c.opts.constraints.length);
      expect(dx).toBeLessThan(1e-3);
      expect(de).toBeLessThan(1e-4);
    });
  }
  it('UFF branch (forcefield: "uff") matches Python UFF with the same constraints', () => {
    const c = golden<any[]>('rdkit/ff.json')[0];
    const r = ff(c.rmol as RMol, { ...c.opts, forcefield: 'uff' });
    expect(r.ff).toBe('UFF');
    const dx = maxAbsDiff(r.coords, c.expectedUFF.coords);
    log(`ff UFF ${c.name}: max|dx| = ${dx.toExponential(2)} A, |dE| = ${Math.abs(r.energy - c.expectedUFF.energy).toExponential(2)}`);
    expect(dx).toBeLessThan(1e-3);
    expect(Math.abs(r.energy - c.expectedUFF.energy)).toBeLessThan(1e-4);
    // a stiff distance restraint pulls its pair to the target
    const cons = (c.opts.constraints as Constraint[]).filter((k) => k.kind === 'distance');
    const k0 = cons[0] as Extract<Constraint, { kind: 'distance' }>;
    const d = Math.hypot(...[0, 1, 2].map((q) => r.coords[k0.i][q] - r.coords[k0.j][q]));
    expect(Math.abs(d - k0.min)).toBeLessThan(0.15);
  });
});

describe('labile_embed vs from_smiles (ETKDGv3, seed 0xC0FFEE, 10 confs, MMFF 500)', () => {
  const g = golden<{ multi: any[]; single: any[] }>('rdkit/embed.json');
  for (const c of g.multi) {
    it(`${c.smiles}: per-conformer MMFF energies`, () => {
      const r = embed(c.rmol_noHs as RMol, { addHs: true, numConfs: c.numConfs, randomSeed: c.seed, etkdg: 'v3', optimize: 'mmff', maxIters: c.maxIters });
      const rs = embed({ smiles: c.smiles }, { addHs: true, numConfs: c.numConfs, randomSeed: c.seed, etkdg: 'v3', optimize: 'mmff', maxIters: c.maxIters });
      expect(r.mol.atoms.length).toBe(c.numAtoms);
      expect(r.confs.length).toBe(c.confs.length);
      expect(r.mmff).toBe('ok');
      const eDiff = c.confs.map((q: any, k: number) => Math.abs(r.confs[k].energy! - q.energy));
      const sDiff = c.confs.map((q: any, k: number) => Math.abs(rs.confs[k].energy! - q.energy));
      const xDiff = c.confs.map((q: any, k: number) => maxAbsDiff(r.confs[k].coords, q.coords));
      log(`embed ${c.smiles}: via RMol max|dE| ${Math.max(...eDiff).toExponential(2)}, via SMILES ${Math.max(...sDiff).toExponential(2)}, max|dx| ${Math.max(...xDiff).toExponential(2)}, best ${r.best} (py ${c.best}), statuses ${r.confs.map((q) => q.status).join('')}`);
      // same RDKit version, same RNG algorithm: the conformer ensembles are expected to agree; an
      // ensemble that differs only by emscripten vs native float behaviour would show up here
      expect(Math.max(...sDiff)).toBeLessThan(1e-3);
      expect(Math.max(...eDiff)).toBeLessThan(1e-3);
      expect(r.best).toBe(c.best);
      expect(rs.best).toBe(c.best);
      for (const q of r.confs) expect(q.status).toBe(0);
      // heavy-atom connectivity and orders survive
      const bonds = (m: RMol) => m.bonds.map((b) => `${Math.min(b.i, b.j)}-${Math.max(b.i, b.j)}:${b.type}`).sort();
      expect(bonds(r.mol)).toEqual(c.bonds_hs.map((b: number[]) => `${Math.min(b[0], b[1])}-${Math.max(b[0], b[1])}:${b[2]}`).sort());
    });
  }
  for (const c of g.single) {
    it(`${c.smiles}: single EmbedMolecule + MMFFOptimizeMolecule${c.dummy ? ' (dummy -> D)' : ''}`, () => {
      const r = embed(c.rmol_noHs as RMol, { addHs: true, numConfs: 1, randomSeed: 0xc0ffee, maxIters: 200, dummyToDeuterium: c.dummy });
      const dx = maxAbsDiff(r.mol.coords!, c.coords);
      log(`embed1 ${c.smiles}: max|dx| ${dx.toExponential(2)}, E ${r.confs[0].energy} (py ${c.energy})`);
      expect(r.mol.atoms.map((a) => a.z)).toEqual(c.zs);
      expect(r.mol.atoms.map((a) => a.iso ?? 0)).toEqual(c.isos);
      expect(r.confs[0].status).toBe(c.status);
      expect(Math.abs(r.confs[0].energy! - c.energy)).toBeLessThan(1e-3);
      expect(dx).toBeLessThan(1e-3);
    });
  }
  it('optimize: none returns ETKDG coordinates without energies', () => {
    const r = embed({ smiles: 'CCO' }, { numConfs: 2, randomSeed: 7, optimize: 'none' });
    expect(r.mmff).toBe('none');
    expect(r.confs.length).toBe(2);
    expect(r.confs[0].energy).toBeNull();
  });
  it('reports MMFF-untypable molecules and keeps the ETKDG coordinates', () => {
    const r = embed({ smiles: '[Fe]' }, { numConfs: 1, randomSeed: 1 });
    expect(r.mmff).toBe('untyped');
    expect(r.confs[0].energy).toBeNull();
    expect(r.mol.coords!.length).toBe(1);
  });
});

describe('labile_add_hs vs Molecule.add_hydrogens', () => {
  for (const c of golden<any[]>('rdkit/addhs.json')) {
    it(`${c.name}: new H atoms, their bonds and coordinates`, () => {
      const r = addHs(c.rmol as RMol, { sanitize: 'fallback' });
      expect(r.atoms.slice(0, c.n_heavy).map((a) => a.z)).toEqual(c.rmol.atoms.map((a: any) => a.z));
      expect(r.atoms.map((a) => a.z)).toEqual(c.expected.numbers);
      const dx = maxAbsDiff(r.coords!, c.expected.coords);
      log(`addHs ${c.name}: max|dx| ${dx.toExponential(2)}`);
      expect(dx).toBeLessThan(1e-6);
      // existing coordinates untouched
      expect(maxAbsDiff(r.coords!.slice(0, c.n_heavy), c.rmol.coords)).toBeLessThan(1e-12);
      const hb = r.bonds.filter((b) => b.i >= c.n_heavy || b.j >= c.n_heavy).map((b) => [Math.min(b.i, b.j), Math.max(b.i, b.j)]);
      expect(hb.sort()).toEqual((c.expected.hbonds as number[][]).map((b) => [Math.min(...b), Math.max(...b)]).sort());
    });
  }
});

describe('labile_determine_bonds', () => {
  for (const c of golden<any[]>('rdkit/bonds.json')) {
    it(`${c.name} (charge ${c.charge}): bond orders`, () => {
      const b = determineBonds(c.numbers, c.coords, c.charge);
      const key = (x: any) => `${Math.min(x.i, x.j)}-${Math.max(x.i, x.j)}:${x.type}`;
      expect(b.map(key).sort()).toEqual(c.bonds.map(key).sort());
    });
  }
  it('throws on an impossible charge', () => {
    const c = golden<any[]>('rdkit/bonds.json')[0];
    expect(() => determineBonds(c.numbers, c.coords, 7)).toThrow(RDKitError);
  });
});

describe('labile_parse', () => {
  for (const c of golden<any[]>('rdkit/parse.json')) {
    if (c.fmt === 'cdxml') {
      it(`cdxml ${c.file}: fragments and combined SMILES`, () => {
        const r = parse(c.text, 'cdxml', { removeHs: false });
        expect(r.fragments.length).toBe(c.nFragments);
        expect(r.fragments.map((f) => f.mol.atoms.length)).toEqual(c.fragmentAtoms);
        expect(r.combined.mol.atoms.length).toBe(c.combinedAtoms);
        expect(r.combined.smiles).toBe(c.smiles);
      });
      continue;
    }
    it(`${c.fmt} ${JSON.stringify(c.text).slice(0, 36)}: atoms, charges, radicals, bond orders`, () => {
      const r = parse(c.text, c.fmt as 'molblock', c.opts);
      expect(r.mol.atoms).toEqual(c.rmol.atoms);
      expect(r.mol.bonds).toEqual(c.rmol.bonds);
      expect(r.formalCharge).toBe(c.formalCharge);
      expect(r.numRadicals).toBe(c.numRadicals);
      expect(r.has3D).toBe(c.has3D);
      expect(r.smiles).toBe(c.smiles);
      if (c.rmol.coords) expect(maxAbsDiff(r.mol.coords!, c.rmol.coords)).toBeLessThan(1e-3); // mol block precision 1e-4
      else expect(r.mol.coords).toBeUndefined();
    });
  }
  it('mol2 and pdb parse', () => {
    const m = parse(golden<any[]>('rdkit/parse.json').find((c) => c.fmt === 'molblock').text, 'molblock');
    const pdb = molblockToPdb(m.mol);
    expect(parse(pdb, 'pdb').mol.atoms.length).toBe(m.mol.atoms.length);
    expect(() => parse('not a mol2 file', 'mol2')).toThrow(RDKitError);
  });
});

/** a minimal PDB block (HETATM + CONECT) so the pdb path is exercised without a fixture */
function molblockToPdb(m: RMol): string {
  const el = (z: number) => ({ 1: 'H', 6: 'C', 7: 'N', 8: 'O' } as Record<number, string>)[z] ?? 'X';
  const lines = m.coords!.map((c, k) =>
    `HETATM${String(k + 1).padStart(5)} ${(el(m.atoms[k].z) + (k + 1)).padEnd(4)} LIG A   1    ${c.map((v) => v.toFixed(3).padStart(8)).join('')}  1.00  0.00          ${el(m.atoms[k].z).padStart(2)}`);
  return lines.join('\n') + '\nEND\n';
}

describe('labile_molblock', () => {
  for (const c of golden<any[]>('rdkit/molblock.json')) {
    it(`${c.name}: identical to MolToMolBlock of molecule.to_rdkit`, () => {
      expect(molblock(c.rmol as RMol)).toBe(c.expected);
    });
  }
});
