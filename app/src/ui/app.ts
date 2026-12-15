// Boot: core + viewer + swappable control scheme, a desktop-style menu bar and toolbar, and the
// sidebar sections listed in features.json. Commands are actions (ctx.actions) so the menus,
// toolbar and keyboard shortcuts all run the same code.
import { EditorCore, ELEMENTS } from './core';
import type { Ctx, Ui, MenuDef, MenuItem, ToolMount } from './types';
import { Viewer } from './viewer';
import { post, job } from '../api';
// tool panels are lazy chunks; the glob keeps the dynamic import analysable by Vite
const toolModules = import.meta.glob('./tools/*.ts');
import { GROUPS } from './groups';
import { setupSessions } from './session';
import { menubar, comboOf } from './menu';
import { dialog } from './dialog';
import { h } from './tools/util';
import { setupFiles } from './tools/io';
import { mountBuildInfo } from './buildinfo';
import { ControlScheme } from './controls/base';
import { LabileScheme } from './controls/labile';
import { GaussViewScheme } from './controls/gaussview';
import { IQmolScheme } from './controls/iqmol';
import { AvogadroScheme } from './controls/avogadro';

const SCHEMES: Record<string, typeof ControlScheme> = { labile: LabileScheme, gaussview: GaussViewScheme, iqmol: IQmolScheme, avogadro: AvogadroScheme };
const BAR_ELEMENTS = ['H', 'C', 'N', 'O', 'F', 'P', 'S', 'Cl', 'Br'];
const $ = (id: string) => document.getElementById(id)!;

const core = new EditorCore();
const viewer = new Viewer($('viewport'), core);

const ui: Ui = {
  status(msg: string, cls = '') { const s = $('status'); s.textContent = msg; s.className = cls; s.title = msg; },
  busy(on: boolean, text = 'computing…') { const b = $('busy'); b.textContent = text; b.classList.toggle('hidden', !on); },
  log(msg: string) { ui.logs.push(msg); ui.emit('log', msg); },
  logs: [] as string[],
  _h: {} as Ui['_h'],
  on(ev: string, fn: (...a: any[]) => void) { (this._h[ev] ||= []).push(fn); },
  emit(ev: string, ...a: any[]) { for (const f of this._h[ev] || []) f(...a); },
  openModify: null, // set by geometry tool
  setEnergy: (text: string) => { $('energy').textContent = text; $('energy').title = text; },
  error(e: any) { console.error(e); ui.status(String(e.message || e), 'warn'); ui.log('ERROR ' + (e.message || e) + (e.trace ? '\n' + e.trace : '')); },
};

const ctx: Ctx = { core, viewer, ui, post, job, scheme: null, actions: {} };
window.labile = ctx; // for debugging and Playwright

// ---- control schemes ------------------------------------------------------------------
let schemeId: string | null = null;
function setScheme(id: string) {
  ctx.scheme?.detach();
  const S = SCHEMES[id];
  schemeId = id;
  ctx.scheme = new S(ctx);
  ctx.scheme.attach();
  const tools = $('tools');
  tools.innerHTML = '';
  for (const t of S.tools) {
    const b = h('button', { title: `${t} tool` }, t.replace(/([A-Z])/g, ' $1').replace(/^./, (c) => c.toUpperCase()));
    b.onclick = () => { ctx.scheme.setTool(t); [...tools.children].forEach((x) => x.classList.toggle('active', x === b)); };
    if (t === ctx.scheme.tool) b.classList.add('active');
    tools.appendChild(b);
  }
  localStorage.setItem('labile.scheme', id);
  ui.status(`controls: ${S.label}`);
}

// ---- element bar ------------------------------------------------------------------------
function elementBar() {
  const bar = $('elementbar');
  for (const el of BAR_ELEMENTS) bar.appendChild(h('button', { class: 'el', title: `Draw ${el}`, onclick: () => setElement(el) }, el));
  bar.appendChild(h('button', { id: 'more-el', class: 'el', title: 'More elements and substituent groups', onclick: () => periodicTable() }, '…'));
}
export function setElement(el: string) {
  core.element = el;
  core.group = null;
  $('more-el').textContent = BAR_ELEMENTS.includes(el) ? '…' : el;
  [...$('elementbar').children].forEach((b) => b.classList.toggle('active', b.textContent === el));
  ui.status(`drawing ${el}`);
}
// a substituent group is a drawing tool like an element (see groups.js)
export function setGroup(name: string, smiles: string) {
  core.group = { name, smiles };
  $('more-el').textContent = name;
  [...$('elementbar').children].forEach((b) => b.classList.toggle('active', b.id === 'more-el'));
  ui.status(`group ${name}: click an H to replace it, an atom to grow from it, or empty space to place it`);
}
function periodicTable() {
  const layout = [
    'H,,,,,,,,,,,,,,,,,He', 'Li,Be,,,,,,,,,,,B,C,N,O,F,Ne', 'Na,Mg,,,,,,,,,,,Al,Si,P,S,Cl,Ar',
    'K,Ca,Sc,Ti,V,Cr,Mn,Fe,Co,Ni,Cu,Zn,Ga,Ge,As,Se,Br,Kr', 'Rb,Sr,Y,Zr,Nb,Mo,Tc,Ru,Rh,Pd,Ag,Cd,In,Sn,Sb,Te,I,Xe',
    'Cs,Ba,La,Hf,Ta,W,Re,Os,Ir,Pt,Au,Hg,Tl,Pb,Bi,Po,At,Rn'];
  const pt = h('div', { class: 'ptable' });
  for (const r of layout) for (const el of r.split(',')) {
    if (!el) { pt.append(h('span')); continue; }
    pt.append(h('button', { style: ELEMENTS[el] ? '' : 'opacity:.5', onclick: () => { setElement(el); ctx.closeDialog(); } }, el));
  }
  const gt = h('div', { class: 'gtable' }, ...Object.entries(GROUPS).map(([name, smi]) =>
    h('button', { title: smi, onclick: () => { setGroup(name, smi); ctx.closeDialog(); } }, name)));
  const custom = h('input', { type: 'text', placeholder: 'Custom group SMILES, attach at *, e.g. [*]C1CC1', style: 'flex:1' });
  const useCustom = () => {
    const s = custom.value.trim();
    if (!s) return;
    setGroup(s.length > 8 ? 'custom' : s, s.includes('*') ? s.replace(/\[?\*\]?/, '[*]') : `[*]${s}`);
  };
  dialog({ title: 'Elements and groups', width: 560, cancel: 'Close',
    body: [h('div', { class: 'sub' }, 'Element'), pt, h('div', { class: 'sub' }, 'Group'), gt, h('div', { class: 'row' }, custom)],
    actions: [{ label: 'Use custom group', run: useCustom }] });
}

// ---- actions shared by menus, toolbar and keys --------------------------------------------
const hasAtoms = () => core.mol.atoms.length > 0;
const hasSel = () => core.selection.size > 0;
Object.assign(ctx.actions, {
  undo: { label: 'Undo', key: 'Ctrl+Z', run: () => core.undo(), enabled: () => core.undoStack.length > 0 },
  redo: { label: 'Redo', key: 'Ctrl+Y', run: () => core.redo(), enabled: () => core.redoStack.length > 0 },
  selectAll: { label: 'Select all', key: 'Ctrl+A', run: () => core.select(core.mol.atoms.map((_, i) => i)), enabled: hasAtoms },
  selectNone: { label: 'Select none', key: 'Esc', run: () => core.clearSelection(), enabled: hasSel },
  invertSel: { label: 'Invert selection', run: () => core.select(core.mol.atoms.map((_, i) => i).filter((i) => !core.selection.has(i))), enabled: hasAtoms },
  selectFragment: { label: 'Select fragment', run: () => { const s = [...core.selection]; if (s.length) core.select(core.fragmentOf(s[0])); }, enabled: hasSel },
  deleteSel: { label: 'Delete selected', key: 'Del', run: () => core.removeAtoms([...core.selection]), enabled: hasSel },
  clearAll: { label: 'Clear structure', run: () => core.setMolecule({ atoms: [], bonds: [], charge: 0, mult: 1 }, { label: 'clear' }), enabled: hasAtoms },
  fit: { label: 'Fit to view', key: 'F', run: () => viewer.fit() },
  centerSel: { label: 'Center on selection', run: () => { viewer.target.set(...core.centroid([...core.selection])); viewer.camera.lookAt(viewer.target); }, enabled: hasSel },
  elements: { label: 'Elements and groups…', run: () => periodicTable() },
  help: { label: 'Mouse and keyboard', key: 'F1', run: () => helpDialog() },
  about: { label: 'About labile', run: () => aboutDialog() },
});
const viewMenu = (): MenuItem[] => [
  { action: 'fit' }, { action: 'centerSel' },
  { label: 'Look along', submenu: () => (['x', 'y', 'z'] as const).map((a) => ({ label: `${a} axis`, run: () => viewer.viewAlong(a) })) },
  { sep: true },
  { label: 'Style', submenu: () => [['ballstick', 'Ball and stick'], ['licorice', 'Licorice'], ['spacefill', 'Space filling'], ['wire', 'Wireframe']]
    .map(([v, l]) => ({ label: l, checked: () => viewer.style === v, run: () => { viewer.style = v; viewer.rebuild(); localStorage.setItem('labile.style', v); } })) },
  { label: 'Labels', submenu: () => [['orders', 'Bond orders'], ['indices', 'Atom numbers'], ['elements', 'Element symbols'], ['charges', 'Partial charges']]
    .map(([k, l]) => ({ label: l, checked: () => viewer.showLabels[k], run: () => { viewer.showLabels[k] = !viewer.showLabels[k]; viewer.rebuild(); } })) },
  { label: 'Background', submenu: () => ([[0x000000, 'Black'], [0xffffff, 'White (figures)']] as Array<[number, string]>)
    .map(([c, l]) => ({ label: l, checked: () => viewer.bg === c, run: () => { viewer.bg = c; viewer.renderer.setClearColor(c); $('viewport').style.background = `#${c.toString(16).padStart(6, '0')}`; } })) },
  { sep: true },
  { label: 'Mouse controls', submenu: () => Object.entries(SCHEMES).map(([id, S]) => ({ label: S.label, checked: () => schemeId === id, run: () => setScheme(id) })) },
  { label: 'Panels', submenu: () => [['left', 'Left sidebar'], ['right', 'Right sidebar']]
    .map(([id, l]) => ({ label: l, checked: () => !$(id).classList.contains('hidden'), run: () => { $(id).classList.toggle('hidden'); viewer.resize?.(); window.dispatchEvent(new Event('resize')); } })) },
];
const MENUS: MenuDef[] = [
  { label: 'File', items: () => [
    { action: 'newSession' }, { label: 'Sessions', submenu: () => ctx.sessionItems?.() ?? [] }, { action: 'renameSession' }, { action: 'deleteSession' },
    { sep: true }, { action: 'open' }, { label: 'Examples', submenu: () => ctx.exampleItems?.() ?? [] },
    { sep: true }, { action: 'saveOrca' }, { action: 'saveGaussian' }, { action: 'saveXyz' },
    { sep: true }, { action: 'saveImage' }, { action: 'exportMolden' },
  ] },
  { label: 'Edit', items: () => [
    { action: 'undo' }, { action: 'redo' }, { sep: true },
    { action: 'selectAll' }, { action: 'selectNone' }, { action: 'invertSel' }, { action: 'selectFragment' }, { sep: true },
    { action: 'deleteSel' }, { action: 'clearAll' }, { sep: true },
    { action: 'addH' }, { action: 'stripH' }, { sep: true }, { action: 'elements' },
  ] },
  { label: 'View', items: viewMenu },
  { label: 'Compute', items: () => [
    { action: 'minimize' }, { action: 'gfnts' }, { sep: true }, { action: 'orbitals' }, { sep: true },
    { label: 'Solvent', submenu: () => ctx.solventItems?.() ?? [] },
    { label: 'Engine', submenu: () => ctx.engineItems?.() ?? [] },
  ] },
  { label: 'Help', items: () => [{ action: 'help' }, { sep: true }, { action: 'about' }] },
];

function helpDialog() {
  const S = SCHEMES[schemeId!];
  const mouse = h('div', { class: 'muted', html: ctx.scheme.help ?? S.help });
  const keys: Array<[string, string]> = [
    ['H C N O F P S', 'pick the drawing element (L = Cl, B = Br, I = I)'], ['…', 'any element, or a substituent group'],
    ['0 – 4 over a bond', 'set its order: 0 → 0.5, 1–3 integer, 4 → 1.5'], ['Del', 'delete the hovered bond or atom, or the selection'],
    ['2–4 atoms + a number', 'type a length, angle or dihedral and press Enter'], ['M', 'Minimize'], ['T', 'GFN TS'],
    ['F', 'fit to view'], ['Tab / ↑ ↓', 'step through the orbital list'], ['Ctrl+Z / Ctrl+Y', 'undo / redo'],
    ['Ctrl+O', 'open a file'], ['Ctrl+S', 'save for ORCA'], ['Esc', 'clear the selection, close a dialog'],
  ];
  dialog({ title: 'Mouse and keyboard', width: 640, cancel: 'Close',
    body: [h('div', { class: 'sub' }, `Mouse: ${S.label}`), mouse, h('div', { class: 'sub' }, 'Keyboard'),
      h('div', { class: 'help-grid' }, ...keys.flatMap(([k, v]) => [h('b', {}, k), h('span', {}, v)]))] });
}
function aboutDialog() {
  dialog({ title: 'About labile', width: 520, cancel: 'Close', body: [
    h('div', {}, 'Transition-state sketches with partial bonds as floats, fast GFN energies and tracked frontier orbitals.'),
    h('div', { class: 'muted' }, 'Minimize: MMFF94 with partial bonds held at calibrated TS lengths. GFN TS: GFN1-xTB relax with partial bonds held, then a GFN2-xTB single point (tblite). Energies are electronic and only comparable within one method and solvent.'),
    h('div', { class: 'muted' }, 'Sessions are kept in this browser. Save for ORCA or Gaussian writes the DFT input; partial bonds become the TS hint.'),
  ] });
}

// ---- keyboard ------------------------------------------------------------------------------
const ELEMENT_KEYS: Record<string, string> = { h: 'H', c: 'C', n: 'N', o: 'O', f: 'F', s: 'S', p: 'P', l: 'Cl', b: 'Br', i: 'I' };
function onKey(e: KeyboardEvent) {
  if (!$('modal').classList.contains('hidden')) return; // dialogs own the keyboard
  const typing = (e.target as HTMLElement).closest('input, textarea, select');
  const combo = comboOf(e);
  // Ctrl shortcuts and F-keys work everywhere except while typing in a field
  if ((!typing || combo === 'Ctrl+S' || combo === 'Ctrl+O') && (e.ctrlKey || e.metaKey || /^F\d+$/.test(e.key))) {
    const hit = Object.values(ctx.actions).find((a) => a.key === combo);
    if (hit) { e.preventDefault(); if (!hit.enabled || hit.enabled()) hit.run(); return; }
    if (combo === 'Ctrl+Shift+Z') { e.preventDefault(); core.redo(); return; }
  }
  if (typing || e.ctrlKey || e.metaKey || e.altKey) return;
  const k = e.key;
  const hov = viewer.hover;
  if (k === 'Delete' || k === 'Backspace') {
    if (hov?.type === 'bond') core.setOrder(hov.i, hov.j, 0);
    else if (core.selection.size) core.removeAtoms([...core.selection]);
    else if (hov?.type === 'atom') core.removeAtoms([hov.index]);
    return;
  }
  if (k === 'Escape') { core.clearSelection(); viewer.animateMode(null); return; }
  if (k === 'F' || (k === 'f' && !hov)) { viewer.fit(); return; }
  if (k === 'm' || k === 'M') { ctx.actions.minimize?.run(); return; }
  if (k === 't' || k === 'T') { ctx.actions.gfnts?.run(); return; }
  // digits over a bond: set order directly. 0 -> 0.5 partial, 1-3 integer, 4 -> 1.5
  if (/^[0-4]$/.test(k) && hov?.type === 'bond') {
    const o = ({ 0: 0.5, 1: 1, 2: 2, 3: 3, 4: 1.5 } as Record<string, number>)[k];
    core.setOrder(hov.i, hov.j, o);
    ui.status(`bond ${hov.i + 1}–${hov.j + 1}: ${o}`);
    return;
  }
  // element keys only pick the drawing element. They never change the atom under the cursor:
  // a stray key over a TS sketch would silently mutate it.
  const el = ELEMENT_KEYS[k.toLowerCase()];
  if (el && k.length === 1) { setElement(el); return; }
  ui.emit('key', e);
}

// ---- status bar / empty state ------------------------------------------------------------------
core.on('select', () => {
  const ids = core.selectionOrdered();
  const m = core.measure(ids);
  $('selinfo').textContent = ids.length
    ? `${ids.map((i) => core.mol.atoms[i].el + (i + 1)).join(' ')}${m ? ` · ${m.kind} ${m.value.toFixed(m.kind === 'distance' ? 3 : 1)} ${m.unit}` : ''}`
    : `${core.mol.atoms.length} atoms · charge ${core.mol.charge} · multiplicity ${core.mol.mult}`;
});
core.on('change', (d: any) => {
  if (d?.topology || d?.load || d?.meta) core.emit('select');
  $('empty').classList.toggle('hidden', core.mol.atoms.length > 0);
});

// ---- sidebar sections ----------------------------------------------------------------------------
async function mountTools(features: { tools: Array<{ name: string; title: string; side?: string; open?: boolean; enabled?: boolean }> }) {
  for (const t of features.tools) {
    if (!t.enabled) continue;
    const side = $(t.side === 'right' ? 'right' : 'left').querySelector('.sections')!;
    const det = h('details', { class: 'panel', 'data-tool': t.name });
    det.open = !!t.open;
    det.append(h('summary', {}, t.title), h('div', { class: 'body' }));
    side.appendChild(det);
    try {
      const load = toolModules[`./tools/${t.name}.ts`];
      if (!load) throw new Error('no such tool module');
      const mod = (await load()) as { mount: ToolMount };
      mod.mount(ctx, det.querySelector<HTMLElement>('.body')!, det);
    } catch (e: any) {
      det.querySelector('.body')!.append(h('span', { class: 'warn' }, `failed to load ${t.name}: ${e.message}`));
      console.error(e);
    }
  }
}

async function boot() {
  const features = await (await fetch(`${import.meta.env.BASE_URL}features.json`, { cache: 'no-store' })).json();
  const start = localStorage.getItem('labile.scheme') || features.defaultScheme;
  setScheme(SCHEMES[start] ? start : features.defaultScheme);
  viewer.bg = 0x000000;
  viewer.renderer.setClearColor(0x000000);
  const style = localStorage.getItem('labile.style');
  if (style) { viewer.style = style; viewer.rebuild(); }
  elementBar();
  setElement('C');
  $('undo').onclick = () => core.undo();
  $('redo').onclick = () => core.redo();
  $('fit').onclick = () => viewer.fit();
  window.addEventListener('keydown', onKey);
  setupFiles(ctx);
  await mountTools(features);
  ctx.session = setupSessions(ctx, $('sessionbar'));
  menubar(ctx, $('menus'), MENUS.map((m) => ({ ...m })));
  // restore the last session, or start an empty one. Examples load only when picked.
  ctx.session.start();
  mountBuildInfo();
  $('empty').classList.toggle('hidden', core.mol.atoms.length > 0);
}

// An example opens in a session of its own (session.js): its SM on screen, every structure in
// Snapshots with the SM as reference. The session that was open is kept.
async function loadExample(file: string) {
  const d = await (await fetch(`${import.meta.env.BASE_URL}examples/${file}`, { cache: 'no-cache' })).json();
  const k = Math.max(0, d.entries.findIndex((e: any) => e.role === d.show));
  ctx.session.forExample(d);
  core.setMolecule(d.entries[k].molecule, { keepUndo: false });
  viewer.fit();
  if (ctx.seedSnapshots?.(d.entries, { replace: true, ref: 0 })) ctx.restoreSnapshot?.(k);
  ui.emit('example', d);
  ctx.session.persist();
  ui.status(`${d.title}. Snapshots: ΔE relative to the starting material.`);
  return d;
}
ctx.loadExample = loadExample;
boot();
