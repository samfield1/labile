// Substituent groups as drawing tools. A group is chosen from the element picker (the "…"
// button) exactly like an element; in Build, clicking an H replaces it with the group, clicking
// a heavy atom grows the group from it, and clicking empty space places the group H-capped.
// SMILES carry the attachment point as [*].
import { post } from './api.js';

export const GROUPS = {
  Me: '[*]C', Et: '[*]CC', iPr: '[*]C(C)C', tBu: '[*]C(C)(C)C', Ph: '[*]c1ccccc1', vinyl: '[*]C=C',
  OH: '[*]O', OMe: '[*]OC', NH2: '[*]N', NMe2: '[*]N(C)C', NO2: '[*][N+](=O)[O-]', CN: '[*]C#N',
  CO2Me: '[*]C(=O)OC', CHO: '[*]C=O', Ac: '[*]C(C)=O', CF3: '[*]C(F)(F)F',
  amidine: '[*]C(=N)N', OTs: '[*]OS(=O)(=O)c1ccc(C)cc1', SiMe3: '[*][Si](C)(C)C', Bpin: '[*]B1OC(C)(C)C(C)(C)O1',
};

const cache = new Map(); // smiles -> fragment from /api/fragment

async function fragment(smiles) {
  if (!cache.has(smiles)) cache.set(smiles, await post('/api/fragment', { smiles }));
  return cache.get(smiles);
}

// Replace H `target` (or grow from heavy atom `target`) with the current group.
export async function attachGroup(ctx, target) {
  const g = ctx.core.group;
  try {
    ctx.core.attachFragment(target, await fragment(g.smiles));
    ctx.ui.status(`attached ${g.name}`);
  } catch (e) { ctx.ui.error(e); }
}

// Place the current group as a new H-capped fragment centred at point p.
export async function placeGroup(ctx, p) {
  const { core, ui } = ctx;
  const g = core.group;
  try {
    const m = await post('/api/smiles', { smiles: g.smiles.replaceAll('[*]', '[H]') });
    const c = [0, 1, 2].map((k) => m.atoms.reduce((s, a) => s + [a.x, a.y, a.z][k], 0) / m.atoms.length);
    core.checkpoint(`place ${g.name}`);
    const off = core.mol.atoms.length;
    for (const a of m.atoms) core.mol.atoms.push({ el: a.el, x: a.x - c[0] + p[0], y: a.y - c[1] + p[1], z: a.z - c[2] + p[2] });
    for (const b of m.bonds) core.mol.bonds.push({ i: b.i + off, j: b.j + off, order: b.order });
    core.mol.charge += m.charge || 0;
    core.emit('change', { topology: true });
    ui.status(`placed ${g.name}`);
  } catch (e) { ui.error(e); }
}
