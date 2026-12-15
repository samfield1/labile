// prep.ts (smiles / load / addh / fragment / mol export) vs the Python reference
// (tools/goldens/prep_goldens.py: labile.server endpoints on RDKit 2026.09.3).
import { beforeAll, describe, expect, it } from 'vitest';
import { golden, maxAbsDiff } from '../helpers/golden';
import { addh, fragment, load, molblock, smiles } from '../../app/src/engine/prep';
import { loadRDKit } from '../../app/src/engine/rdkit';
import type { MolJSON } from '../../app/src/engine/types';

beforeAll(async () => {
  await loadRDKit();
});

const log = (...a: unknown[]) => console.log('[prep]', ...a);
const xyz = (m: MolJSON) => m.atoms.map((a) => [a.x, a.y, a.z]);

/** the MolJSON must equal the reference: coordinates to tol, everything else exactly */
function expectSame(got: MolJSON, want: MolJSON, tol: number, label: string): number {
  expect(got.atoms.map((a) => a.el), label).toEqual(want.atoms.map((a) => a.el));
  expect(got.bonds, label).toEqual(want.bonds);
  expect(got.charge, label).toBe(want.charge);
  expect(got.mult, label).toBe(want.mult);
  expect(got.title ?? '', label).toBe(want.title ?? '');
  const dx = maxAbsDiff(xyz(got), xyz(want));
  expect(dx, label).toBeLessThan(tol);
  return dx;
}

async function run<T>(f: () => Promise<T>): Promise<T | { error: string }> {
  try {
    return await f();
  } catch (e: any) {
    return { error: e.message };
  }
}

describe('/api/smiles', () => {
  for (const c of golden<any[]>('prep/smiles.json')) {
    it(`${JSON.stringify(c.body)}`, async () => {
      const t0 = performance.now();
      const got = await run(() => smiles(c.body));
      const ms = performance.now() - t0;
      if (c.expected.error) {
        expect(got).toEqual(c.expected);
        return;
      }
      const dx = expectSame(got as MolJSON, c.expected, 1e-5, c.body.smiles);
      log(`smiles ${c.body.smiles}: max|dx| ${dx.toExponential(2)}, ${ms.toFixed(0)} ms, charge ${(got as MolJSON).charge} mult ${(got as MolJSON).mult}`);
    });
  }
});

describe('/api/load', () => {
  golden<any[]>('prep/loads.json').forEach((c, k) => {
    const what = `${c.body.fmt}${c.body.charge !== undefined ? ` charge=${c.body.charge}` : ''}${c.body.mult !== undefined ? ` mult=${c.body.mult}` : ''} #${k}`;
    it(what, async () => {
      const got = await run(() => load(c.body));
      if (c.expected.error) {
        expect(got).toEqual(c.expected);
        return;
      }
      // Same ETKDG conformer and MMFF energies (checked to 1e-4 kcal/mol), but the 111-atom CDXML
      // molecule is a soft, flat 500-step MMFF minimisation, so native and wasm float differences
      // leave ~0.01-0.03 A (median 0.009) on every atom; everything else here agrees to 1e-11.
      const dx = expectSame(got as MolJSON, c.expected, c.body.fmt === 'cdxml' ? 0.05 : 1e-5, what);
      log(`load ${what}: ${(got as MolJSON).atoms.length} atoms, max|dx| ${dx.toExponential(2)}, charge ${(got as MolJSON).charge} mult ${(got as MolJSON).mult}`);
    });
  });
  it('charge is taken from the caller for xyz, from formal charges for mol blocks, overridden when passed', async () => {
    const L = golden<any[]>('prep/loads.json');
    expect((await load(L[1].body)).charge).toBe(1); // xyz charge=1
    expect((await load(L[4].body)).charge).toBe(1); // mol block: [NH3+]
    expect((await load(L[5].body)).charge).toBe(2); // sdf, charge passed
    expect((await load(L[3].body)).charge).toBe(0); // xyz with no charge: 0 (explicit default, never perceived)
  });
});

describe('/api/addh', () => {
  for (const c of golden<any[]>('prep/addh.json')) {
    it(c.name, async () => {
      const got = await addh({ molecule: c.molecule });
      const dx = expectSame(got, c.expected, 1e-6, c.name);
      log(`addh ${c.name}: ${c.molecule.atoms.length} -> ${got.atoms.length} atoms, max|dx| ${dx.toExponential(2)}`);
      expect(maxAbsDiff(xyz(got).slice(0, c.molecule.atoms.length), xyz(c.molecule))).toBe(0);
    });
  }
});

describe('/api/fragment', () => {
  for (const c of golden<any[]>('prep/fragment.json')) {
    it(JSON.stringify(c.body.smiles), async () => {
      const got: any = await run(() => fragment(c.body));
      if (c.expected.error) {
        expect(got).toEqual(c.expected);
        return;
      }
      expect(got.dummy).toBe(c.expected.dummy);
      expect(got.anchor).toBe(c.expected.anchor);
      const dx = expectSame(got.molecule, c.expected.molecule, 1e-5, c.body.smiles);
      log(`fragment ${JSON.stringify(c.body.smiles)}: dummy ${got.dummy} anchor ${got.anchor}, max|dx| ${dx.toExponential(2)}`);
    });
  }
});

describe('/api/export mol|sdf', () => {
  for (const c of golden<any[]>('prep/export.json')) {
    it(`${c.name}: MolToMolBlock(to_rdkit)`, async () => {
      expect(await molblock(c.molecule)).toBe(c.expected);
    });
  }
});
