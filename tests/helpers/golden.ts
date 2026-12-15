// Golden fixtures from the Python reference (tools/goldens/, branch desktop) and static data.
import { readFileSync, existsSync } from 'node:fs';
import { resolve } from 'node:path';
import { registerBasis, type BasisJSON } from '../../app/src/engine/shells';

export const ROOT = resolve(__dirname, '../..');

export function golden<T = any>(rel: string): T {
  return JSON.parse(readFileSync(resolve(ROOT, 'tests/goldens', rel), 'utf8')) as T;
}

export function hasGolden(rel: string): boolean {
  return existsSync(resolve(ROOT, 'tests/goldens', rel));
}

export function publicFile(rel: string): Buffer {
  return readFileSync(resolve(ROOT, 'app/public', rel));
}

/** Both GFN basis tables are registered when shells.ts is imported; kept for explicitness. */
export function loadBases(): void {
  for (const lv of [1, 2]) registerBasis(JSON.parse(readFileSync(resolve(ROOT, `app/src/data/gfn${lv}-basis.json`), 'utf8')) as BasisJSON);
}

/** max |a - b| over two equal-length numeric arrays (nested arrays are flattened). */
export function maxAbsDiff(a: ArrayLike<number> | number[][], b: ArrayLike<number> | number[][]): number {
  const fa = flat(a), fb = flat(b);
  if (fa.length !== fb.length) throw new Error(`length mismatch ${fa.length} vs ${fb.length}`);
  let d = 0;
  for (let k = 0; k < fa.length; k++) d = Math.max(d, Math.abs(fa[k] - fb[k]));
  return d;
}

export function flat(a: any): number[] {
  if (ArrayBuffer.isView(a)) return Array.from(a as unknown as ArrayLike<number>);
  return (a as any[]).flat(Infinity) as number[];
}
