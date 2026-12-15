import { describe, expect, it } from 'vitest';
import { golden, loadBases } from '../helpers/golden';
import { fmtD, fmtE, fmtF, writeMolden } from '../../app/src/engine/molden';
import type { BasisLevel } from '../../app/src/engine/types';

loadBases();
const cases = golden<Record<string, any>>('cases.json');

describe('Python-format helpers', () => {
  it('fixed', () => {
    expect(fmtF(1.5, 16, 10)).toBe('    1.5000000000');
    expect(fmtF(-0.00000000001, 16, 10)).toBe('   -0.0000000000');
    expect(fmtF(-0, 8, 2)).toBe('   -0.00');
    expect(fmtF(-12.3456789, 0, 8)).toBe('-12.34567890');
    expect(fmtF(2, 0, 6)).toBe('2.000000');
  });
  it('exponent', () => {
    expect(fmtE(0.12345678901, 18, 10)).toBe('  1.2345678901e-01');
    expect(fmtE(0, 18, 10)).toBe('  0.0000000000e+00');
    expect(fmtE(-1234.5, 18, 10)).toBe(' -1.2345000000e+03');
    expect(fmtE(1.5e123, 18, 10)).toBe(' 1.5000000000e+123');
    expect(fmtE(9.99999999999e-5, 18, 10)).toBe('  1.0000000000e-04');
  });
  it('int', () => {
    expect(fmtD(7, 5)).toBe('    7');
    expect(fmtD(123456, 4)).toBe('123456');
  });
});

describe('writeMolden is byte identical to basis.write_molden', () => {
  for (const name of ['formamide_gfn1', 'formamide_gfn2', 'da_endo_ts_gfn2']) {
    it(name, () => {
      const g = golden<any>(`basis/molden_${name}.json`);
      const m = cases[g.case];
      const z = m.atoms.map((a: any) => ({ H: 1, C: 6, N: 7, O: 8 } as any)[a.el]);
      const xyz = m.atoms.map((a: any) => [a.x, a.y, a.z]);
      const b = Buffer.from(g.C, 'base64');
      const C = { n: g.nao, m: g.nmo, a: new Float64Array(b.buffer.slice(b.byteOffset, b.byteOffset + b.byteLength)) };
      const text = writeMolden(z, xyz, C, g.energies, g.occupations, g.level as BasisLevel);
      expect(text).toBe(g.text);
      expect(text.includes('[5D]')).toBe(g.text.includes('[5D]'));
    });
  }
});
