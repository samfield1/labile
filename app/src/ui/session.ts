// Sessions: editor state kept in the browser like app data, never as a file format. A session is
// the structure on screen, its snapshots, and the example it came from (for the citation).
// New starts another session and keeps the old one; a session is only removed by selecting it,
// choosing File › Delete session…, and confirming in the dialog. Saved on every change, so a reload loses nothing.
import { h, debounce } from './tools/util';
import { dialog } from './dialog';
import type { Ctx } from './types';

interface SessionMeta { id: string; name: string; created: number; updated: number }
interface SessionIndex { active: string | null; list: SessionMeta[] }

const INDEX = 'labile.sessions.v1';
const DATA = (id: string) => `labile.session.v1.${id}`;
const LEGACY_SNAPS = 'labile.snapshots.v1';

const stamp = (t = Date.now()) => new Date(t).toLocaleString(undefined, { month: 'short', day: 'numeric', hour: '2-digit', minute: '2-digit' });
const newId = () => Date.now().toString(36) + Math.random().toString(36).slice(2, 6);
const read = (k: string, dflt: any) => { try { return JSON.parse(localStorage.getItem(k) as string) ?? dflt; } catch { return dflt; } };

export function setupSessions(ctx: Ctx, el: HTMLElement) {
  const { core, ui, viewer } = ctx;
  let index: SessionIndex = read(INDEX, { active: null, list: [] });
  let active: SessionMeta | null = null;
  let example: any = null; // {title, meta} of the example this session was opened from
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

  function apply(data: any) {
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

  function open(id: string) {
    if (active && active.id !== id) persist();
    active = index.list.find((s) => s.id === id)!;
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
    const s: SessionMeta = { id: newId(), name, created: Date.now(), updated: Date.now() };
    index.list.push(s);
    index.active = s.id;
    active = s;
    writeIndex();
    apply(null);
    persist();
    render();
    return s;
  }

  function remove(id: string) {
    const s = index.list.find((x) => x.id === id);
    index.list = index.list.filter((x) => x.id !== id);
    localStorage.removeItem(DATA(id));
    if (active?.id === id) active = null;
    writeIndex();
    const next = [...index.list].sort((a, b) => b.updated - a.updated)[0];
    if (next) open(next.id); else create();
    ui.status(`deleted session ${s?.name ?? ''}`);
  }

  // ---- menu bar: switcher; New / Rename / Delete live in the File menu --------------------------
  const sel = h('select', { title: 'Sessions are kept in this browser and saved on every change', 'aria-label': 'Session' });
  sel.onchange = () => open(sel.value);
  el.append(h('span', { class: 'faint' }, 'Session'), sel);

  function render() {
    sel.replaceChildren(...[...index.list].sort((a, b) => b.updated - a.updated)
      .map((s) => h('option', { value: s.id, selected: s.id === active?.id }, `${s.name} · ${stamp(s.updated)}`)));
    sel.value = active?.id ?? '';
  }

  function renameDialog() {
    const inp = h('input', { type: 'text', value: active!.name, style: 'width:100%' });
    dialog({ title: 'Rename session', body: [inp],
      actions: [{ label: 'Rename', primary: true, run: () => { const v = inp.value.trim(); if (v) { active!.name = v; persist(); render(); } } }] });
    inp.select();
  }
  function deleteDialog() {
    const n = ctx.snapshotState?.().snaps.length ?? 0;
    const target = active!;
    dialog({ title: 'Delete session', body: [
      h('div', {}, `Delete “${target.name}”?`),
      h('div', { class: 'muted' }, `Its structure and ${n} snapshot${n === 1 ? '' : 's'} are removed from this browser. This cannot be undone.`),
    ], actions: [{ label: 'Delete', danger: true, run: () => remove(target.id) }] });
  }
  Object.assign(ctx.actions, {
    newSession: { label: 'New session', run: () => { create(); ui.status('new session'); } },
    renameSession: { label: 'Rename session…', run: renameDialog },
    deleteSession: { label: 'Delete session…', run: deleteDialog },
  });
  // File › Sessions: switch from the menu as well as from the menu-bar select
  ctx.sessionItems = () => [...index.list].sort((a, b) => b.updated - a.updated)
    .map((s) => ({ label: `${s.name} · ${stamp(s.updated)}`, checked: () => s.id === active?.id, run: () => open(s.id) }));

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
    const id = index.list.some((s) => s.id === index.active) ? index.active! : index.list[0].id;
    open(id);
    return true;
  }

  // an example opens in a session of its own, unless the current one is empty
  function forExample(d: any) {
    if (isEmpty()) { active!.name = d.title || active!.name; } else create(d.title || undefined);
    example = { title: d.title, meta: d.meta };
    render();
  }

  return { start, create, open, forExample, persist, get active() { return active; } };
}
