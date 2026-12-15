// Build panel: SMILES, add H, charge & multiplicity (explicit). Groups live in the element picker.
import { h, row, btn } from './util.js';

export function mount(ctx, body) {
  const { core, post, ui } = ctx;
  const smi = h('input', { type: 'text', placeholder: 'SMILES (dot-separate fragments)', style: 'flex:1' });
  const go = async (append) => {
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
  core.on('change', () => { charge.value = core.mol.charge; mult.value = core.mol.mult; electrons(); });
  const eInfo = h('span', { class: 'muted' });
  function electrons() {
    const Z = { H: 1, He: 2, Li: 3, B: 5, C: 6, N: 7, O: 8, F: 9, Na: 11, Mg: 12, Al: 13, Si: 14, P: 15, S: 16, Cl: 17, K: 19, Br: 35, I: 53 };
    let n = -core.mol.charge;
    for (const a of core.mol.atoms) n += Z[a.el] ?? 0;
    const ok = (n % 2 === 0) === (core.mol.mult % 2 === 1);
    eInfo.innerHTML = `${n} electrons · ${ok ? '<span class="ok">parity ok</span>' : '<span class="warn">charge/multiplicity parity mismatch</span>'}`;
  }

  body.append(
    row(smi), row(btn('Replace', () => go(false), 'Enter'), btn('Add', () => go(true), 'Shift+Enter: add as new fragment')),
    row(h('label', {}, 'charge', charge), h('label', {}, 'mult', mult)), eInfo,
    row(
      btn('Add H', async () => { try { core.setMolecule(await post('/api/addh', { molecule: core.toJSON() }), { label: 'add H' }); } catch (e) { ui.error(e); } }, 'saturate valences (RDKit); partial bonds < 0.5 ignored'),
      btn('Strip H', () => core.removeAtoms(core.mol.atoms.map((a, i) => (a.el === 'H' ? i : -1)).filter((i) => i >= 0))),
    ),
    row(
      btn('Delete sel.', () => core.removeAtoms([...core.selection])),
      btn('Select fragment', () => { const s = [...core.selection]; if (s.length) core.select(core.fragmentOf(s[0])); }),
      btn('Invert sel.', () => core.select(core.mol.atoms.map((_, i) => i).filter((i) => !core.selection.has(i)))),
    ),
    h('div', { class: 'muted' }, 'Keys: element letter picks the drawing element (h c n o f s p, l=Cl, b=Br); … picks any element or a group (Me, Ph, CO2Me…). Click an H in Build to replace it. 0–4 over a bond sets order (0→0.5, 4→1.5), Del deletes hovered/selected, Ctrl+Z/Y.'),
  );
  electrons();
}

export function appendMol(core, m) {
  core.checkpoint('add fragment');
  const off = core.mol.atoms.length;
  // place to the right of the current molecule
  const xs = core.mol.atoms.map((a) => a.x);
  const maxX = xs.length ? Math.max(...xs) : 0;
  const mx = Math.min(...m.atoms.map((a) => a.x));
  const shift = maxX - mx + 3.5;
  for (const a of m.atoms) core.mol.atoms.push({ el: a.el, x: a.x + shift, y: a.y, z: a.z });
  for (const b of m.bonds) core.mol.bonds.push({ i: b.i + off, j: b.j + off, order: b.order });
  core.mol.charge += m.charge;
  core.emit('change', { topology: true });
}
