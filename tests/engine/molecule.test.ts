// molecule.ts vs the Python reference (goldens tools/goldens/prep_goldens.py) plus unit tests.
import { beforeAll, describe, expect, it } from 'vitest';
import { golden } from '../helpers/golden';
import {
  addHydrogens, copyMol, fragments, fromJSON, fromXyz, normalizeBonds, orderOf, perceiveBonds,
  rdkitGraph, toJSON, toRMol, toXyz, fromRMol,
} from '../../app/src/engine/molecule';
import { loadRDKit } from '../../app/src/engine/rdkit';
import type { MolJSON } from '../../app/src/engine/types';

const cases = golden<Record<string, MolJSON>>('cases.json');

beforeAll(async () => {
  await loadRDKit();
});

describe('wire format', () => {
  it('fromJSON requires a charge and never infers one', () => {
    expect(() => fromJSON({ atoms: [], bonds: [] } as any)).toThrow('charge is required and is never inferred');
    expect(() => fromJSON({ atoms: [], bonds: [], charge: null } as any)).toThrow('charge is required');
    expect(fromJSON({ atoms: [], bonds: [], charge: 0 }).mult).toBe(1);
  });
  it('bonds are normalised i<j, deduplicated keeping the first position, orders stay floats', () => {
    const m = fromJSON({
      atoms: [{ el: 'C', x: 0, y: 0, z: 0 }, { el: 'C', x: 1, y: 0, z: 0 }, { el: 'C', x: 2, y: 0, z: 0 }],
      bonds: [{ i: 2, j: 1, order: 1 }, { i: 0, j: 1, order: 0.42 }, { i: 1, j: 2, order: 2 }],
      charge: 0,
    });
    expect(m.bonds).toEqual([[1, 2, 2], [0, 1, 0.42]]);
    expect(orderOf(m, 2, 1)).toBe(2);
    expect(orderOf(m, 0, 2)).toBe(0);
  });
  it('toJSON rounds bond orders to 4 dp and keeps the rest', () => {
    const m = fromJSON({ atoms: [{ el: 'H', x: 0, y: 0, z: 0 }, { el: 'H', x: 0.7, y: 0, z: 0 }], bonds: [{ i: 0, j: 1, order: 0.123456 }], charge: 0, title: 't' });
    expect(toJSON(m).bonds).toEqual([{ i: 0, j: 1, order: 0.1235 }]);
    expect(toJSON(m).title).toBe('t');
  });
  it('round trips every golden case', () => {
    for (const [name, d] of Object.entries(cases)) {
      const r = toJSON(fromJSON(d));
      expect(r.atoms, name).toEqual(d.atoms);
      expect(r.bonds.map((b) => [b.i, b.j, b.order]), name).toEqual(d.bonds.map((b) => [Math.min(b.i, b.j), Math.max(b.i, b.j), b.order]));
    }
  });
});

describe('xyz', () => {
  it('toXyz matches the reference format; fromXyz reads it back and perceives bonds', () => {
    const m = fromJSON(cases.formamide);
    const t = toXyz(m);
    expect(t.split('\n')[0]).toBe('6');
    expect(t.split('\n')[1]).toBe('formamide');
    const back = fromXyz(t, { charge: 0 });
    expect(back.numbers).toEqual(m.numbers);
    expect(back.title).toBe('formamide');
    // one C=O double bond, others single (RDKit DetermineBonds)
    expect(back.bonds.filter((b) => b[2] === 2).length).toBe(1);
    expect(back.bonds.length).toBe(5);
  });
  it('falls back to the radii connectivity when RDKit cannot assign orders (impossible charge)', () => {
    const t = toXyz(fromJSON(cases.water));
    const m = fromXyz(t, { charge: 7 });
    expect(m.bonds.map((b) => b[2])).toEqual([1, 1]);
    expect(m.charge).toBe(7);
  });
  it('perceive: tolerance 1.2 on covalent radii, and d > 0.4 A', () => {
    const m = fromJSON(cases.water);
    perceiveBonds(m, 1.2, false);
    expect(m.bonds.length).toBe(2);
    m.coords[1] = m.coords[0].slice();
    m.coords[1][0] += 0.3;
    perceiveBonds(m, 1.2, false);
    expect(orderOf(m, 0, 1)).toBe(0);
  });
});

describe('fragments', () => {
  it('connected components over bonds >= 0.5', () => {
    const m = fromJSON(cases.da_endo_ts);
    expect(fragments(m).length).toBe(1);
    expect(fragments(m, 0.4).length).toBe(1);
    const d = fromJSON(cases.da_reactants);
    expect(fragments(d).length).toBe(2);
    // the half bonds (0.5) join the TS; cutting at 0.6 would split the two partners
    expect(fragments(m, 0.6).length).toBe(2);
  });
});

describe('to_rdkit / from_rdkit interop', () => {
  it('toRMol rounds explicitly and drops partial bonds', () => {
    const m = fromJSON({
      atoms: Array.from({ length: 8 }, (_, k) => ({ el: 'C', x: k, y: 0, z: 0 })),
      bonds: [[0, 1, 0.42], [1, 2, 0.5], [2, 3, 1.2], [3, 4, 1.25], [4, 5, 1.74], [5, 6, 2.5], [6, 7, 2.51]].map(([i, j, order]) => ({ i, j, order })),
      charge: 0,
    });
    const r = toRMol(m);
    expect(r.bonds.map((b) => [b.i, b.j, b.type])).toEqual([[1, 2, 1], [2, 3, 1], [3, 4, 1.5], [4, 5, 1.5], [5, 6, 2], [6, 7, 3]]);
    expect(r.atoms.every((a) => a.noImplicit === true && a.chg === undefined)).toBe(true);
  });
  it('fromRMol: charge from formal charges, multiplicity from radicals', () => {
    const m = fromRMol({ atoms: [{ z: 7, chg: 1 }, { z: 6, rad: 1 }, { z: 8, chg: -1 }], bonds: [{ i: 0, j: 1, type: 1.5 }], coords: [[0, 0, 0], [1, 0, 0], [2, 0, 0]] }, undefined, 'x');
    expect(m.charge).toBe(0);
    expect(m.mult).toBe(2);
    expect(m.bonds).toEqual([[0, 1, 1.5]]);
  });
  it('addHydrogens keeps the coordinates, appends H atoms bonded 1.0 and keeps partial bonds', () => {
    const m = fromJSON({
      atoms: [{ el: 'C', x: 0, y: 0, z: 0 }, { el: 'C', x: 1.4, y: 0, z: 0 }, { el: 'C', x: 2.2, y: 1.2, z: 0 }, { el: 'C', x: 3, y: 2.3, z: 0.4 }],
      bonds: [{ i: 0, j: 1, order: 1 }, { i: 1, j: 2, order: 2 }, { i: 2, j: 3, order: 0.5 }], charge: 0,
    });
    const h = addHydrogens(m);
    expect(h.numbers.length).toBe(12);
    expect(h.coords.slice(0, 4)).toEqual(m.coords);
    expect(orderOf(h, 2, 3)).toBe(0.5);
    expect(h.bonds.filter((b) => b[1] >= 4).every((b) => b[2] === 1)).toBe(true);
    expect(copyMol(m).bonds).toEqual(m.bonds);
  });
});

describe('rdkitGraph vs embed._rdkit_graph (graph captured before sanitisation)', () => {
  for (const c of golden<any[]>('prep/graphs.json')) {
    it(`${c.name} (kekule ${c.kekule})`, () => {
      const g = rdkitGraph(fromJSON({ ...c.molecule, atoms: c.molecule.atoms ?? [] } as MolJSON), c.kekule);
      expect(g.atoms).toEqual(c.expected.atoms);
      const key = (b: any) => `${Math.min(b.i, b.j)}-${Math.max(b.i, b.j)}:${b.type}`;
      expect(g.bonds.map(key)).toEqual(c.expected.bonds.map(key));
    });
  }
});
