// Snapshots: store structures with their energies, compare in kcal/mol, restore any of them.
// A barrier or a selectivity is two snapshots: e.g. GFN TS on the major TS, store; GFN TS on
// the minor TS, store; set the major as reference. Energies are only compared when method,
// solvent and molecular formula all match. Stored with the session (session.js).
import { h, row, btn } from './util';
import { dialog } from '../dialog';
import type { ToolMount } from '../types';
import type { Molecule } from '../core';

interface Snap { name: string; mol: any; energy: number | null; method: string | null; solvent: string | null; formula: string }

const HARTREE_KCAL = 627.509474;

export const mount: ToolMount = (ctx, body) => {
  const { core, ui } = ctx;
  let snaps: Snap[] = [];
  let ref = 0;
  let current = -1;      // row whose structure is on screen (restored or just stored)
  let edited = false;    // structure changed since it was restored/stored
  let restoring = false;
  core.on('change', (d: any) => {
    if (restoring || current < 0 || edited || !(d?.geometry || d?.topology)) return;
    edited = true;
    render();
  });
  const save = () => ctx.sessionChanged?.();
  ctx.snapshotState = () => ({ snaps, ref, current, edited });
  ctx.loadSnapshotState = (st?: any) => {
    ({ snaps = [], ref = 0, current = -1, edited = false } = st || {});
    render();
  };

  const formula = (mol: { atoms: Array<{ el: string }> } = core.mol) => {
    const c: Record<string, number> = {};
    for (const a of mol.atoms) c[a.el] = (c[a.el] || 0) + 1;
    return Object.keys(c).sort().map((e) => e + (c[e] > 1 ? c[e] : '')).join('');
  };
  // prefill from precomputed entries {name, molecule, energy, method, solvent}; first one is the reference
  ctx.seedSnapshots = (entries: any[], { replace = false, ref: r = 0 }: { replace?: boolean; ref?: number } = {}) => {
    if (snaps.length && !replace) return false;
    snaps = entries.map((e) => ({ name: e.name, mol: e.molecule, energy: e.energy, method: e.method, solvent: e.solvent ?? null, formula: formula(e.molecule) }));
    ref = r; current = -1; edited = false;
    render();
    return true;
  };
  const level = (s: Snap) => `${s.method}${s.solvent ? `, ALPB ${s.solvent}` : ', gas phase'}`;
  const comparable = (a?: Snap, b?: Snap) => !!(a && b && a.energy !== null && b.energy !== null && a.method === b.method && a.solvent === b.solvent && a.formula === b.formula);

  const list = h('div');
  function render() {
    save();
    list.innerHTML = '';
    if (!snaps.length) {
      list.append(h('div', { class: 'faint' }, 'Store the structure on screen with its current energy. Run GFN TS first to give it one. Click a stored row to bring it back.'));
      return;
    }
    const r = snaps[ref];
    const t = h('table', { class: 't' }, h('tr', {}, h('th', {}, 'Structure'), h('th', {}, 'ΔE (kcal/mol)'), h('th', {}, '')));
    snaps.forEach((s, k) => {
      let d: string | HTMLElement = '—';
      if (k === ref && s.energy !== null) d = h('span', { class: 'refmark' }, 'ref');
      else if (comparable(s, r)) { const x = (s.energy! - r.energy!) * HARTREE_KCAL; d = `${x >= 0 ? '+' : ''}${x.toFixed(1)}`; }
      else if (s.energy !== null && r?.energy !== null) d = s.formula !== r.formula ? 'formula≠' : 'level≠';
      const cur = k === current;
      t.append(h('tr', { class: 'click' + (cur ? ' cur' : ''), onclick: () => restore(k), title: s.energy === null ? 'no energy (structure only)' : `${s.energy.toFixed(6)} Eh · ${level(s)} · ${s.formula}` },
        h('td', {}, h('span', { class: 'cur-mark' }, cur ? (edited ? '▷' : '▶') : ''), s.name, cur && edited ? h('span', { class: 'muted' }, ' (edited)') : null),
        h('td', { class: 'num' }, d),
        h('td', { class: 'actions' }, k === ref ? null : h('button', { class: 'mini', title: 'Compare every other snapshot to this one', onclick: (e: Event) => { e.stopPropagation(); ref = k; render(); } }, 'Set ref'),
          h('button', { class: 'mini', title: 'Delete this snapshot', 'aria-label': 'Delete', onclick: (e: Event) => { e.stopPropagation(); snaps.splice(k, 1); ref = Math.min(ref, Math.max(0, snaps.length - 1)); current = current === k ? -1 : current - Number(current > k); render(); } }, '✕'))));
    });
    list.append(t);
    if (r?.energy !== null && r) list.append(h('div', { class: 'faint' }, `Relative to ${r.name}. ${level(r)}, electronic energy.`));
    list.append(row(btn('Clear all…', () => dialog({ title: 'Clear snapshots', body: [h('div', {}, `Delete all ${snaps.length} snapshots in this session? This cannot be undone.`)], actions: [{ label: 'Delete all', danger: true, run: () => { snaps = []; ref = 0; current = -1; render(); } }] }))));
  }

  function restore(k: number) {
    const s = snaps[k];
    restoring = true;
    try { core.setMolecule(s.mol, { label: `restore ${s.name}` }); } finally { restoring = false; }
    current = k; edited = false;
    render();
    ui.status(`showing ${s.name}`);
  }
  ctx.restoreSnapshot = restore;

  const name = h('input', { type: 'text', placeholder: 'Name, e.g. major TS', style: 'flex:1;min-width:0' });
  const store = () => {
    const e = core.energy && !core.energy.stale ? core.energy : null;
    snaps.push({ name: name.value.trim() || core.mol.title || `snapshot ${snaps.length + 1}`, mol: core.toJSON(),
      energy: e ? e.hartree : null, method: e ? e.method : null, solvent: core.solvent || null, formula: formula() });
    name.value = '';
    current = snaps.length - 1; edited = false;
    render();
    ui.status(e ? `stored with E = ${e.hartree.toFixed(6)} Eh [${e.method}]` : 'stored without an energy (run GFN TS first to include one)', e ? '' : 'warn');
  };
  name.addEventListener('keydown', (ev) => { if (ev.key === 'Enter') { ev.preventDefault(); store(); } });
  body.append(row(name, btn('Store', store, 'store the structure on screen and its current energy')), list);
  render();
};
