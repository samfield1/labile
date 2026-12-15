// Molden writer, port of basis.write_molden (desktop reference), byte for byte.
// Molden order is p (x, y, z) and spherical d ([5D]: d0, d+1, d-1, d+2, d-2). Contraction
// coefficients are written the way xtb writes them (multiplying unnormalised primitives).

import { ANGSTROM_TO_BOHR, symbolOf } from './elements';
import { primNorm, shellsFor } from './shells';
import type { BasisLevel, Mat } from './types';

const padL = (s: string, w: number) => (s.length >= w ? s : ' '.repeat(w - s.length) + s);

/** Python `format(v, f'{w}.{p}f')`: right-aligned fixed notation, negative zero keeps its sign. */
export function fmtF(v: number, width: number, prec: number): string {
  let s = Math.abs(v).toFixed(prec);
  if (v < 0 || Object.is(v, -0)) s = '-' + s;
  return padL(s, width);
}

/** Python `format(v, f'{w}.{p}e')`: mantissa with `prec` digits, exponent sign and >= 2 digits. */
export function fmtE(v: number, width: number, prec: number): string {
  const t = Math.abs(v).toExponential(prec); // d.ddde+x
  const [mant, ex] = t.split('e');
  const sign = ex[0] === '-' ? '-' : '+';
  const digits = ex.replace(/^[+-]/, '').padStart(2, '0');
  let s = `${mant}e${sign}${digits}`;
  if (v < 0 || Object.is(v, -0)) s = '-' + s;
  return padL(s, width);
}

/** Python `format(n, f'{w}d')`. */
export function fmtD(n: number, width: number): string {
  return padL(String(Math.trunc(n)), width);
}

const MOLDEN_L = ['s', 'p', 'd'];

export function writeMolden(
  numbers: ArrayLike<number>,
  coordsAng: ArrayLike<ArrayLike<number>>,
  C: Mat,
  energies: ArrayLike<number>,
  occupations: ArrayLike<number>,
  level: BasisLevel,
  title = 'labile',
): string {
  const out: string[] = ['[Molden Format]', `[Title]\n${title}`, '[Atoms] AU'];
  for (let k = 0; k < numbers.length; k++) {
    const z = numbers[k];
    const p = [0, 1, 2].map((i) => coordsAng[k][i] * ANGSTROM_TO_BOHR);
    out.push(`${symbolOf(z).padEnd(2)} ${fmtD(k + 1, 5)} ${fmtD(z, 4)} ${fmtF(p[0], 16, 10)} ${fmtF(p[1], 16, 10)} ${fmtF(p[2], 16, 10)}`);
  }
  const gto = out.length; // index of "[GTO]" once pushed
  out.push('[GTO]');
  const perm: number[] = [];
  let pos = 0;
  let hasD = false;
  for (let k = 0; k < numbers.length; k++) {
    out.push(`${fmtD(k + 1, 5)} 0`);
    for (const sh of shellsFor(numbers[k], level)) {
      out.push(` ${MOLDEN_L[sh.l]} ${fmtD(sh.exps.length, 4)} 1.00`);
      for (let q = 0; q < sh.exps.length; q++) {
        out.push(`  ${fmtE(sh.exps[q], 18, 10)} ${fmtE(sh.coefs[q] * primNorm(sh.exps[q], sh.l), 18, 10)}`);
      }
      if (sh.l === 0) perm.push(pos);
      else if (sh.l === 1) perm.push(pos + 2, pos, pos + 1); // x y z from (y z x)
      else {
        hasD = true;
        perm.push(pos + 2, pos + 3, pos + 1, pos + 4, pos); // molden 5D from tblite (-2..2)
      }
      pos += 2 * sh.l + 1;
    }
    out.push('');
  }
  if (hasD) out.splice(gto, 0, '[5D]');
  out.push('[MO]');
  for (let m = 0; m < C.m; m++) {
    out.push('Sym= a');
    out.push(`Ene= ${fmtF(energies[m], 0, 8)}`);
    out.push('Spin= Alpha');
    out.push(`Occup= ${fmtF(occupations[m], 0, 6)}`);
    for (let a = 0; a < perm.length; a++) out.push(`${fmtD(a + 1, 6)} ${fmtF(C.a[perm[a] * C.m + m], 16, 10)}`);
  }
  return out.join('\n') + '\n';
}
