// STUB. The integration worker replaces this with the real endpoint table. Until then every
// post path is "not ported yet" and the only job is the temporary GFN TS in worker/legacy-gfnts.ts.
import { gfnts } from '../worker/legacy-gfnts';

export async function handlePost(path: string, _body: any): Promise<any> {
  throw new Error(`not ported yet: ${path}`);
}

export async function runJob(op: string, body: any, emit: (d: Record<string, any>) => void): Promise<any> {
  if (op === 'gfnts') return gfnts(body.molecule, body.solvent, emit);
  throw new Error(`not ported yet: job ${op}`);
}
