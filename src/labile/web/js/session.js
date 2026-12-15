// Sessions: editor state kept in the browser like app data, never as a file format. A session is
// the structure on screen, its snapshots, and the example it came from (for the citation).
// New starts another session and keeps the old one; a session is only removed by selecting it,
// pressing Delete, and confirming in the modal. Saved on every change, so a reload loses nothing.
import { h, debounce } from './tools/util.js';

const INDEX = 'labile.sessions.v1';
const DATA = (id) => `labile.session.v1.${id}`;
const LEGACY_SNAPS = 'labile.snapshots.v1';

const stamp = (t = Date.now()) => new Date(t).toLocaleString(undefined, { month: 'short', day: 'numeric', hour: '2-digit', minute: '2-digit' });
const newId = () => Date.now().toString(36) + Math.random().toString(36).slice(2, 6);
const read = (k, dflt) => { try { return JSON.parse(localStorage.getItem(k)) ?? dflt; } catch { return dflt; } };

export function setupSessions(ctx, el) {
  const { core, ui, viewer } = ctx;
  let index = read(INDEX, { active: null, list: [] });
  let active = null; // {id, name, created, updated}
  let example = null; // {title, meta} of the example this session was opened from
  let switching = false;

  const writeIndex = () => localStorage.setItem(INDEX, JSON.stringify(index));
  const isEmpty = () => !core.mol.atoms.length && !(ctx.snapshotState?.().snaps.length);

  function persist() {
    if (!active || switching) return;
    active.updated = Date.now();
    try {
      localStorage.setItem(DATA(active.id), JSON.stringify({ mol: core.toJSON(), snapshots: ctx.snapshotState?.(), example }));
      writeIndex();
      render(); // keep the time in the dropdown current
    } catch {
      ui.status('browser storage full: this session is no longer being saved. Delete old sessions.', 'warn');
    }
  }
  const persistSoon = debounce(persist, 300);
  core.on('change', persistSoon);
  window.addEventListener('beforeunload', persist);
  ctx.sessionChanged = persistSoon; // snapshots call this on every edit

  function apply(data) {
    switching = true;
    try {
      core.setMolecule(data?.mol || { atoms: [], bonds: [], charge: 0, mult: 1 }, { keepUndo: false });
      core.undoStack = []; core.redoStack = [];
      core.energy = null;
      ui.setEnergy('—');
      ctx.loadSnapshotState?.(data?.snapshots);
      example = data?.example || null;
      ui.emit('example', example || {});
    } finally { switching = false; }
    viewer.fit();
  }

  function open(id) {
    if (active && active.id !== id) persist();
    active = index.list.find((s) => s.id === id);
    index.active = id;
    writeIndex();
    apply(read(DATA(id), null));
    render();
    ui.status(`session: ${active.name}`);
  }

  // Session01, Session02, ...: one past the highest number in use
  const nextName = () => {
    const n = Math.max(0, ...index.list.map((s) => +(/^Session(\d+)$/.exec(s.name)?.[1] ?? 0)));
    return `Session${String(n + 1).padStart(2, '0')}`;
  };

  function create(name = nextName()) {
    if (active) persist();
    const s = { id: newId(), name, created: Date.now(), updated: Date.now() };
    index.list.push(s);
    index.active = s.id;
    active = s;
    writeIndex();
    apply(null);
    persist();
    render();
    return s;
  }

  function remove(id) {
    const s = index.list.find((x) => x.id === id);
    index.list = index.list.filter((x) => x.id !== id);
    localStorage.removeItem(DATA(id));
    if (active?.id === id) active = null;
    writeIndex();
    const next = [...index.list].sort((a, b) => b.updated - a.updated)[0];
    if (next) open(next.id); else create();
    ui.status(`deleted session ${s?.name ?? ''}`);
  }

  // ---- top bar -------------------------------------------------------------------------------
  const sel = h('select', { title: 'session: kept in this browser, saved on every change' });
  sel.onchange = () => open(sel.value);
  const bNew = h('button', { title: 'start a new session (the current one is kept)', onclick: () => { create(); ui.status('new session'); } }, 'New');
  const bRen = h('button', { title: 'rename this session', onclick: () => renameModal() }, 'Rename');
  const bDel = h('button', { title: 'delete this session (asks first)', onclick: () => deleteModal() }, 'Delete');
  el.append(sel, bNew, bRen, bDel);

  function render() {
    sel.replaceChildren(...[...index.list].sort((a, b) => b.updated - a.updated)
      .map((s) => h('option', { value: s.id, selected: s.id === active?.id }, `${s.name} · ${stamp(s.updated)}`)));
    sel.value = active?.id ?? '';
  }

  function modal(title, body, actions) {
    const m = document.getElementById('modal');
    const close = () => m.classList.add('hidden');
    m.replaceChildren(h('h3', {}, title), ...body,
      h('div', { class: 'row', style: 'margin-top:10px;justify-content:flex-end' },
        h('button', { onclick: close }, 'Cancel'),
        ...actions.map(([label, fn, cls]) => h('button', { class: cls || '', onclick: () => { close(); fn(); } }, label))));
    m.classList.remove('hidden');
    return m;
  }
  function renameModal() {
    const inp = h('input', { type: 'text', value: active.name, style: 'width:100%' });
    const ok = () => { const v = inp.value.trim(); if (v) { active.name = v; persist(); render(); } };
    modal('Rename session', [inp], [['Rename', ok]]);
    inp.addEventListener('keydown', (e) => { if (e.key === 'Enter') { document.getElementById('modal').classList.add('hidden'); ok(); } });
    inp.select();
  }
  function deleteModal() {
    const n = ctx.snapshotState?.().snaps.length ?? 0;
    const target = active;
    modal('Delete session', [
      h('div', {}, `Delete “${target.name}”?`),
      h('div', { class: 'muted' }, `Its structure and ${n} snapshot${n === 1 ? '' : 's'} are removed from this browser. This cannot be undone.`),
    ], [['Delete', () => remove(target.id), 'danger']]);
  }

  // ---- startup -------------------------------------------------------------------------------
  // returns true when a stored session was restored, false when the caller should fill a new one
  function start() {
    if (!index.list.length) {
      const legacy = read(LEGACY_SNAPS, null);
      create();
      if (legacy?.snaps?.length) {
        ctx.loadSnapshotState?.({ snaps: legacy.snaps, ref: legacy.ref ?? 0 });
        persist();
        localStorage.removeItem(LEGACY_SNAPS);
        return true;
      }
      return false;
    }
    const id = index.list.some((s) => s.id === index.active) ? index.active : index.list[0].id;
    open(id);
    return true;
  }

  // an example opens in a session of its own, unless the current one is empty
  function forExample(d) {
    if (isEmpty()) { active.name = d.title || active.name; } else create(d.title || undefined);
    example = { title: d.title, meta: d.meta };
    render();
  }

  return { start, create, open, forExample, persist, get active() { return active; } };
}
