// Snapshots: store structures with their energies, compare in kcal/mol, restore any of them.
// A barrier or a selectivity is two snapshots: e.g. GFN TS on the major TS, store; GFN TS on
// the minor TS, store; set the major as reference. Energies are only compared when method,
// solvent and molecular formula all match. Kept in localStorage so a page refresh keeps them.
import { h, row, btn } from './util.js';

const KEY = 'labile.snapshots.v1';
const HARTREE_KCAL = 627.509474;

export function mount(ctx, body) {
  const { core, ui } = ctx;
  let snaps = [];
  let ref = 0;
  let current = -1;      // row whose structure is on screen (restored or just stored)
  let edited = false;    // structure changed since it was restored/stored
  let restoring = false;
  core.on('change', (d) => {
    if (restoring || current < 0 || edited || !(d?.geometry || d?.topology)) return;
    edited = true;
    render();
  });
  try { ({ snaps = [], ref = 0 } = JSON.parse(localStorage.getItem(KEY)) || {}); } catch { snaps = []; }
  const save = () => { try { localStorage.setItem(KEY, JSON.stringify({ snaps, ref })); } catch { ui.status('snapshots too large to keep across refresh', 'warn'); } };

  const formula = (mol = core.mol) => {
    const c = {};
    for (const a of mol.atoms) c[a.el] = (c[a.el] || 0) + 1;
    return Object.keys(c).sort().map((e) => e + (c[e] > 1 ? c[e] : '')).join('');
  };
  // prefill from precomputed entries {name, molecule, energy, method, solvent}; first one is the reference
  ctx.seedSnapshots = (entries, { replace = false, ref: r = 0 } = {}) => {
    if (snaps.length && !replace) return false;
    snaps = entries.map((e) => ({ name: e.name, mol: e.molecule, energy: e.energy, method: e.method, solvent: e.solvent ?? null, formula: formula(e.molecule) }));
    ref = r; current = -1; edited = false;
    render();
    return true;
  };
  const level = (s) => `${s.method}${s.solvent ? `, ALPB ${s.solvent}` : ', gas phase'}`;
  const comparable = (a, b) => a && b && a.energy !== null && b.energy !== null && a.method === b.method && a.solvent === b.solvent && a.formula === b.formula;

  const list = h('div');
  function render() {
    save();
    list.innerHTML = '';
    if (!snaps.length) {
      list.append(h('div', { class: 'muted' }, 'Store the structure on screen with its current energy. Run GFN TS first to give it one.'));
      return;
    }
    const r = snaps[ref];
    const t = h('table', { class: 't' }, h('tr', {}, h('th', {}, 'name'), h('th', {}, 'ΔE kcal/mol'), h('th', {}, '')));
    snaps.forEach((s, k) => {
      let d = '—';
      if (k === ref && s.energy !== null) d = 'ref';
      else if (comparable(s, r)) { const x = (s.energy - r.energy) * HARTREE_KCAL; d = `${x >= 0 ? '+' : ''}${x.toFixed(1)}`; }
      else if (s.energy !== null && r?.energy !== null) d = s.formula !== r.formula ? 'formula≠' : 'level≠';
      const cur = k === current;
      t.append(h('tr', { class: 'click' + (k === ref ? ' sel' : '') + (cur ? ' cur' : ''), title: s.energy === null ? 'no energy (structure only)' : `${s.energy.toFixed(6)} Eh · ${level(s)} · ${s.formula}` },
        h('td', { onclick: () => restore(k) }, h('span', { class: 'cur-mark' }, cur ? (edited ? '▷' : '▶') : ''), s.name, cur && edited ? h('span', { class: 'muted' }, ' (edited)') : null),
        h('td', {}, d),
        h('td', {}, btn('ref', () => { ref = k; render(); }, 'compare every other snapshot to this one'),
          btn('✕', () => { snaps.splice(k, 1); ref = Math.min(ref, Math.max(0, snaps.length - 1)); current = current === k ? -1 : current - (current > k); render(); }, 'delete'))));
    });
    list.append(t);
    if (r?.energy !== null && r) list.append(h('div', { class: 'muted' }, `relative to ${r.name}: ${level(r)}, electronic energy`));
    list.append(row(btn('Clear all', () => { if (confirm('Delete all snapshots?')) { snaps = []; ref = 0; current = -1; render(); } })));
  }

  function restore(k) {
    const s = snaps[k];
    restoring = true;
    try { core.setMolecule(s.mol, { label: `restore ${s.name}` }); } finally { restoring = false; }
    current = k; edited = false;
    render();
    ui.status(`showing ${s.name}`);
  }
  ctx.restoreSnapshot = restore;

  const name = h('input', { type: 'text', placeholder: 'name (e.g. major TS)', style: 'flex:1' });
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
}
