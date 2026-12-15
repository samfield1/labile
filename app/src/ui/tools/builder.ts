// Structure: SMILES in, charge and multiplicity (explicit, never inferred), electron count.
// Hydrogens and selection commands are in the Edit menu; groups are in the element picker.
import { h, row } from './util';
import type { ToolMount } from '../types';
import type { EditorCore } from '../core';

export const mount: ToolMount = (ctx, body) => {
  const { core, post, ui } = ctx;
  Object.assign(ctx.actions, {
    addH: { label: 'Add hydrogens', run: async () => { try { core.setMolecule(await post('/api/addh', { molecule: core.toJSON() }), { label: 'add H' }); } catch (e) { ui.error(e); } } },
    stripH: { label: 'Remove hydrogens', run: () => core.removeAtoms(core.mol.atoms.map((a, i) => (a.el === 'H' ? i : -1)).filter((i) => i >= 0)) },
  });
  const smi = h('input', { type: 'text', placeholder: 'SMILES, e.g. C=CC=C.C=C', style: 'flex:1' });
  const go = async (append: boolean) => {
    try {
      ui.busy(true, 'embedding…');
      const m = await post('/api/smiles', { smiles: smi.value.trim() });
      if (append && core.mol.atoms.length) appendMol(core, m);
      else core.setMolecule(m);
      ctx.viewer.fit();
      ui.status(`${m.atoms.length} atoms from SMILES; charge ${m.charge} (from formal charges; check it)`);
    } catch (e) { ui.error(e); } finally { ui.busy(false); }
  };
  smi.addEventListener('keydown', (e) => { if (e.key === 'Enter') go(e.shiftKey); });
  const charge = h('input', { type: 'number', step: 1, value: core.mol.charge, title: 'total charge (explicit, never inferred)' });
  const mult = h('input', { type: 'number', step: 1, min: 1, value: core.mol.mult, title: 'spin multiplicity 2S+1' });
  charge.onchange = () => { core.checkpoint('charge'); core.mol.charge = parseInt(charge.value, 10) || 0; core.emit('change', { meta: true }); };
  mult.onchange = () => { core.checkpoint('mult'); core.mol.mult = Math.max(1, parseInt(mult.value, 10) || 1); core.emit('change', { meta: true }); };
  core.on('change', () => { charge.value = String(core.mol.charge); mult.value = String(core.mol.mult); electrons(); });
  const eInfo = h('span', { class: 'muted' });
  function electrons() {
    const Z: Record<string, number> = { H: 1, He: 2, Li: 3, B: 5, C: 6, N: 7, O: 8, F: 9, Na: 11, Mg: 12, Al: 13, Si: 14, P: 15, S: 16, Cl: 17, K: 19, Br: 35, I: 53 };
    let n = -core.mol.charge;
    for (const a of core.mol.atoms) n += Z[a.el] ?? 0;
    const ok = (n % 2 === 0) === (core.mol.mult % 2 === 1);
    eInfo.innerHTML = `${n} electrons · ${ok ? 'parity consistent' : '<span class="warn">charge/multiplicity parity mismatch</span>'}`;
  }

  body.append(
    row(smi),
    h('div', { class: 'faint' }, 'Enter replaces the structure, Shift+Enter adds a fragment.'),
    h('div', { class: 'field' }, h('span', {}, 'Charge'), charge),
    h('div', { class: 'field' }, h('span', {}, 'Multiplicity'), mult),
    eInfo,
  );
  electrons();
};

export function appendMol(core: EditorCore, m: { atoms: any[]; bonds: any[]; charge?: number }) {
  core.checkpoint('add fragment');
  const off = core.mol.atoms.length;
  // place to the right of the current molecule
  const xs = core.mol.atoms.map((a) => a.x);
  const maxX = xs.length ? Math.max(...xs) : 0;
  const mx = Math.min(...m.atoms.map((a) => a.x));
  const shift = maxX - mx + 3.5;
  for (const a of m.atoms) core.mol.atoms.push({ el: a.el, x: a.x + shift, y: a.y, z: a.z });
  for (const b of m.bonds) core.mol.bonds.push({ i: b.i + off, j: b.j + off, order: b.order });
  core.mol.charge += m.charge ?? 0;
  core.emit('change', { topology: true });
}
