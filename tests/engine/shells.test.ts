import { describe, expect, it } from 'vitest';
import { loadBases } from '../helpers/golden';
import { nao, shellsFor, levelOf } from '../../app/src/engine/shells';

describe('shells', () => {
  loadBases();
  it('has every element H-Rn for GFN1 and GFN2', () => {
    for (const lv of [1, 2] as const) for (let z = 1; z <= 86; z++) expect(shellsFor(z, lv).length).toBeGreaterThan(0);
  });
  it('matches the known AO counts (formamide: 18 AOs in GFN1, H gets 1s+2s in GFN1, 1s in GFN2)', () => {
    expect(nao([6, 8, 7, 1, 1, 1], 1)).toBe(18);
    expect(shellsFor(1, 1).length).toBe(2);
    expect(shellsFor(1, 2).length).toBe(1);
  });
  it('maps methods to levels and refuses IPEA1', () => {
    expect(levelOf('GFN1-xTB')).toBe(1);
    expect(levelOf('GFN2-xTB/ALPB(water)')).toBe(2);
    expect(() => shellsFor(6, levelOf('IPEA1-xTB'))).toThrow(/IPEA1/);
  });
});
