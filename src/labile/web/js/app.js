// Boot: core + viewer + swappable control scheme + toggleable tool panels (features.json).
import { EditorCore, ELEMENTS } from './core.js';
import { Viewer } from './viewer.js';
import { post, job } from './api.js';
import { GROUPS } from './groups.js';
import { setupSessions } from './session.js';
import { LabileScheme } from './controls/labile.js';
import { GaussViewScheme } from './controls/gaussview.js';
import { IQmolScheme } from './controls/iqmol.js';
import { AvogadroScheme } from './controls/avogadro.js';

const SCHEMES = { labile: LabileScheme, gaussview: GaussViewScheme, iqmol: IQmolScheme, avogadro: AvogadroScheme };
const $ = (id) => document.getElementById(id);

const core = new EditorCore();
const viewer = new Viewer($('viewport'), core);

const ui = {
  status(msg, cls = '') { const s = $('status'); s.textContent = msg; s.className = cls; },
  busy(on, text = 'computing…') { const b = $('busy'); b.textContent = text; b.classList.toggle('hidden', !on); },
  log(msg) { ui.logs.push(msg); ui.emit('log', msg); },
  logs: [],
  _h: {},
  on(ev, fn) { (this._h[ev] ||= []).push(fn); },
  emit(ev, ...a) { for (const f of this._h[ev] || []) f(...a); },
  openModify: null, // set by geometry tool
  error(e) { console.error(e); ui.status(String(e.message || e), 'warn'); ui.log('ERROR ' + (e.message || e) + (e.trace ? '\n' + e.trace : '')); },
};

const ctx = { core, viewer, ui, post, job, scheme: null };
window.labile = ctx; // for debugging and Playwright

// ---- control schemes ------------------------------------------------------------------
function setScheme(id) {
  ctx.scheme?.detach();
  const S = SCHEMES[id];
  ctx.scheme = new S(ctx);
  ctx.scheme.attach();
  const showHelp = () => { $('help').innerHTML = ctx.scheme.help ?? S.help; };
  showHelp();
  const tools = $('tools');
  tools.innerHTML = '';
  for (const t of S.tools) {
    const b = document.createElement('button');
    b.textContent = t.replace(/([A-Z])/g, ' $1').replace(/^./, (c) => c.toUpperCase());
    b.onclick = () => { ctx.scheme.setTool(t); showHelp(); [...tools.children].forEach((x) => x.classList.toggle('active', x === b)); };
    if (t === ctx.scheme.tool) b.classList.add('active');
    tools.appendChild(b);
  }
  localStorage.setItem('labile.scheme', id);
  ui.status(`controls: ${S.label}`);
}

// ---- element bar ------------------------------------------------------------------------
function elementBar() {
  const bar = $('elementbar');
  for (const el of ['H', 'C', 'N', 'O', 'F', 'P', 'S', 'Cl', 'Br']) {
    const b = document.createElement('button');
    b.className = 'el';
    b.textContent = el;
    b.onclick = () => setElement(el);
    bar.appendChild(b);
  }
  const more = document.createElement('button');
  more.id = 'more-el';
  more.textContent = '…';
  more.title = 'more elements and substituent groups';
  more.onclick = () => periodicTable();
  bar.appendChild(more);
}
export function setElement(el) {
  core.element = el;
  core.group = null;
  const listed = ['H', 'C', 'N', 'O', 'F', 'P', 'S', 'Cl', 'Br'].includes(el);
  $('more-el').textContent = listed ? '…' : el;
  [...$('elementbar').children].forEach((b) => b.classList.toggle('active', b.textContent === el));
  ui.status(`element: ${el}`);
}
// a substituent group is a drawing tool like an element (see groups.js)
export function setGroup(name, smiles) {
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
  const m = $('modal');
  m.innerHTML = '<h3>Element</h3><div class="ptable"></div><h3 style="margin-top:10px">Group</h3><div class="gtable"></div>'
    + '<div class="row" style="margin-top:6px"><input id="pt-smiles" type="text" placeholder="custom group SMILES, attach at * e.g. [*]C1CC1" style="flex:1"><button id="pt-use">Use</button></div>'
    + '<div class="row" style="margin-top:8px"><button id="pt-close">Close</button></div>';
  const gt = m.querySelector('.gtable');
  for (const [name, smi] of Object.entries(GROUPS)) {
    const b = document.createElement('button');
    b.textContent = name;
    b.title = smi;
    b.onclick = () => { setGroup(name, smi); m.classList.add('hidden'); };
    gt.appendChild(b);
  }
  const custom = m.querySelector('#pt-smiles');
  const useCustom = () => {
    const s = custom.value.trim();
    if (!s) return;
    setGroup(s.length > 8 ? 'custom' : s, s.includes('*') ? s.replace(/\[?\*\]?/, '[*]') : `[*]${s}`);
    m.classList.add('hidden');
  };
  m.querySelector('#pt-use').onclick = useCustom;
  custom.addEventListener('keydown', (e) => { if (e.key === 'Enter') useCustom(); });
  const g = m.querySelector('.ptable');
  for (const row of layout) for (const el of row.split(',')) {
    const b = document.createElement(el ? 'button' : 'span');
    if (el) { b.textContent = el; b.onclick = () => { setElement(el); m.classList.add('hidden'); }; if (!ELEMENTS[el]) b.style.opacity = 0.6; }
    g.appendChild(b);
  }
  m.querySelector('#pt-close').onclick = () => m.classList.add('hidden');
  m.classList.remove('hidden');
}

// ---- keyboard ------------------------------------------------------------------------------
const ELEMENT_KEYS = { h: 'H', c: 'C', n: 'N', o: 'O', f: 'F', s: 'S', p: 'P', l: 'Cl', b: 'Br', i: 'I' };
function onKey(e) {
  if (e.target.closest('input, textarea, select')) return;
  const k = e.key;
  const hov = viewer.hover;
  if ((e.ctrlKey || e.metaKey) && k.toLowerCase() === 'z') { e.preventDefault(); e.shiftKey ? core.redo() : core.undo(); return; }
  if ((e.ctrlKey || e.metaKey) && k.toLowerCase() === 'y') { e.preventDefault(); core.redo(); return; }
  if ((e.ctrlKey || e.metaKey) && k.toLowerCase() === 'a') { e.preventDefault(); core.select(core.mol.atoms.map((_, i) => i)); return; }
  if (e.ctrlKey || e.metaKey || e.altKey) return;
  if (k === 'Delete' || k === 'Backspace') {
    if (hov?.type === 'bond') core.setOrder(hov.i, hov.j, 0);
    else if (core.selection.size) core.removeAtoms([...core.selection]);
    else if (hov?.type === 'atom') core.removeAtoms([hov.index]);
    return;
  }
  if (k === 'Escape') { core.clearSelection(); $('modal').classList.add('hidden'); viewer.animateMode(null); return; }
  if (k === 'F' || (k === 'f' && !hov)) { viewer.fit(); return; }
  // digits over a bond: set order directly. 0 -> 0.5 partial, 1-3 integer, 4 -> 1.5
  if (/^[0-4]$/.test(k) && hov?.type === 'bond') {
    const o = { 0: 0.5, 1: 1, 2: 2, 3: 3, 4: 1.5 }[k];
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

// ---- energy readout / selection info ---------------------------------------------------------
core.on('select', () => {
  const ids = core.selectionOrdered();
  const m = core.measure(ids);
  $('selinfo').textContent = ids.length
    ? `selected ${ids.map((i) => core.mol.atoms[i].el + (i + 1)).join(' ')}${m ? `  ${m.kind} ${m.value.toFixed(m.kind === 'distance' ? 3 : 1)}${m.unit}` : ''}`
    : `${core.mol.atoms.length} atoms · charge ${core.mol.charge} · mult ${core.mol.mult}`;
});
core.on('change', (d) => {
  if (d?.topology || d?.load) core.emit('select');
});
ui.setEnergy = (text) => { $('energy').textContent = text; };

// ---- panels ------------------------------------------------------------------------------------
async function mountTools(features) {
  for (const t of features.tools) {
    if (!t.enabled) continue;
    const side = $(t.side === 'right' ? 'right' : 'left');
    const det = document.createElement('details');
    det.className = 'panel';
    det.open = !!t.open;
    det.dataset.tool = t.name;
    det.innerHTML = `<summary>${t.title}</summary><div class="body"></div>`;
    side.appendChild(det);
    try {
      const mod = await import(`./tools/${t.name}.js`);
      mod.mount(ctx, det.querySelector('.body'), det);
    } catch (e) {
      det.querySelector('.body').innerHTML = `<span class="warn">failed to load ${t.name}: ${e.message}</span>`;
      console.error(e);
    }
  }
}

async function boot() {
  const features = await (await fetch('/static/features.json', { cache: 'no-store' })).json();
  const sel = $('scheme');
  for (const id of features.schemes) {
    const o = document.createElement('option');
    o.value = id; o.textContent = SCHEMES[id].label;
    sel.appendChild(o);
  }
  const start = localStorage.getItem('labile.scheme') || features.defaultScheme;
  sel.value = SCHEMES[start] ? start : features.defaultScheme;
  sel.onchange = () => setScheme(sel.value);
  setScheme(sel.value);
  elementBar();
  setElement('C');
  $('undo').onclick = () => core.undo();
  $('redo').onclick = () => core.redo();
  $('fit').onclick = () => viewer.fit();
  window.addEventListener('keydown', onKey);
  await mountTools(features);
  ctx.session = setupSessions(ctx, $('sessionbar'));
  // restore the last session; on a first visit, open the first example in it
  if (ctx.session.start()) return;
  try {
    const list = await (await fetch('/static/examples/index.json', { cache: 'no-cache' })).json();
    if (list.length) await loadExample(list[0].file);
  } catch (e) { ui.error(e); }
}

// An example opens in a session of its own (session.js): its SM on screen, every structure in
// Snapshots with the SM as reference. The session that was open is kept.
async function loadExample(file) {
  const d = await (await fetch(`/static/examples/${file}`, { cache: 'no-cache' })).json();
  const k = Math.max(0, d.entries.findIndex((e) => e.role === d.show));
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
