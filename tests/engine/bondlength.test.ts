// engine/bondlength.ts: the one order <-> length formula shared by editor, Minimize and GFN TS.
import { describe, expect, it } from 'vitest';
import uff from '../../app/src/data/uff.json';
import { bondLength, hasTsData, lambdaTs, orderOfLength, tsLength, uffType } from '../../app/src/engine/bondlength';

const C2 = { el: 'C', orders: [2] }, CR = { el: 'C', orders: [1.5, 1.5] };

describe('bondLength (UFF rest length, half-bond Pauling factor)', () => {
  it('types atoms by hybridisation like UFF', () => {
    expect(uffType('C')).toBe('C_3');
    expect(uffType('C', [1.5, 1.5])).toBe('C_R');
    expect(uffType('C', [2, 1])).toBe('C_2');
    expect(uffType('C', [3])).toBe('C_1');
    expect(uffType('O', [2])).toBe('O_2');
    expect(uffType('H')).toBe('H_');
    expect(uffType('Pd', [1, 1, 1, 1])).toBe('Pd4+2');
    expect(uffType('Cl')).toBe('Cl');
    expect(uffType('C', [1, 0.5])).toBe('C_3'); // half bonds do not change hybridisation
  });
  it('order >= 1 reproduces UFF rest lengths', () => {
    expect(bondLength('C', 'C', 1)).toBeCloseTo(1.514, 3); // C_3-C_3
    expect(bondLength(C2, C2, 2)).toBeCloseTo(1.464 * (1 - 0.1332 * Math.log(2)), 9);
  });
  it('a calibrated pair uses its own factor, any other pair the global one', () => {
    expect(hasTsData('C', 'C')).toBe(true);
    expect(hasTsData('N', 'C')).toBe(true);
    expect(hasTsData('C', 'O')).toBe(false);
    expect(hasTsData('Pd', 'C')).toBe(false);
    expect(lambdaTs('C', 'C')).toBe(uff.lambda_pair['C-C']);
    expect(lambdaTs('Pd', 'C')).toBe(uff.lambda_ts);
  });
  it('a drawn C-C half bond between sp2 carbons is near the ts20 C-C median (2.22 A)', () => {
    expect(Math.abs(tsLength(C2, C2) - 2.221)).toBeLessThan(0.01);
    expect(Math.abs(tsLength(CR, CR) - 2.221)).toBeLessThan(0.03);
  });
  it('is continuous at order 1 and monotonic over (0, 3]', () => {
    expect(bondLength('C', 'O', 1 - 1e-9)).toBeCloseTo(bondLength('C', 'O', 1), 6);
    let prev = Infinity;
    for (let n = 0.05; n <= 3; n += 0.05) {
      const d = bondLength(C2, C2, n);
      expect(d).toBeLessThan(prev);
      prev = d;
    }
  });
  it('orderOfLength inverts bondLength on both branches', () => {
    for (const [a, b] of [[C2, C2], ['C', 'N'], ['Pd', 'C'], ['H', 'O']] as const) {
      for (const n of [0.1, 0.3, 0.5, 0.85, 1, 1.5, 2, 3]) {
        expect(orderOfLength(a, b, bondLength(a, b, n))).toBeCloseTo(n, 9);
      }
    }
  });
});
