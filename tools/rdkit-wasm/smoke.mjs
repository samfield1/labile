// Smoke test of the built module (node >= 18): node smoke.mjs <dir with RDKit_minimal.mjs>
import path from 'node:path';
const dir = path.resolve(process.argv[2] ?? '.');
const create = (await import(path.join(dir, 'RDKit_minimal.mjs'))).default;
const M = await create();
console.log(M.version(), '|', M.labile_version());
const r = JSON.parse(M.labile_embed(JSON.stringify({ smiles: 'C=CC=C' }), JSON.stringify({ numConfs: 1, randomSeed: 12648430, maxIters: 500 })));
console.log(r.error ?? `embed ok: ${r.mol.atoms.length} atoms, MMFF ${r.mmff}, E=${r.confs[0].energy}`);
const c = JSON.parse(M.labile_parse('<?xml version="1.0"?><CDXML><page><fragment><n id="1" Element="6" p="0 0"/></fragment></page></CDXML>', 'cdxml', '{}'));
console.log('cdxml parse:', c.error ?? 'ok');
