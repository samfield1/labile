// Orbitals: frontier list from the last single point; click to draw. "Track" keeps the same
// orbital (by maximum overlap) and the same phase while you edit: the label you clicked follows
// the orbital, and the panel says when its rank changed (an avoided crossing), instead of the
// lobes silently swapping. That is labile commitment 2.
import { h, row, btn, debounce } from './util';
import type { ToolMount } from '../types';

export const mount: ToolMount = (ctx, body) => {
  const { core, post, ui, viewer } = ctx;
  const table = h('div');
  const info = h('div', { class: 'muted num' });
  const iso = h('input', { type: 'range', min: 0.01, max: 0.15, step: 0.005, value: 0.05 });
  const isoV = h('span', { class: 'num muted' }, '0.050');
  const opacity = h('input', { type: 'range', min: 0.2, max: 1, step: 0.05, value: 0.75 });
  const quality = h('select', {}, h('option', { value: '0.45' }, 'draft'), h('option', { value: '0.3', selected: true }, 'normal'), h('option', { value: '0.2' }, 'fine'));
  const track = h('input', { type: 'checkbox', checked: true });
  const liveOrb = h('input', { type: 'checkbox', checked: true });
  const wire = h('input', { type: 'checkbox' });
  let current: string | null = null; // label being shown
  let lastData: any = null;
  let second: string | null = null; // optional second orbital drawn with it (e.g. acceptor next to donor)
  let secondData: any = null;
  const pairInfo = h('div', { class: 'muted' });
  const iboList = h('div');
  let inflight = false, queued = false;

  async function show(label: string, { recompute = true }: { recompute?: boolean } = {}): Promise<void> {
    if (!core.mol.atoms.length) return;
    current = label;
    if (inflight) { queued = true; return; }
    inflight = true;
    try {
      const t0 = performance.now();
      const d = await post('/api/orbital', {
        molecule: core.toJSON(), method: core.method, solvent: core.solvent, label,
        iso: parseFloat(iso.value), spacing: parseFloat(quality.value), recompute,
        max_points: quality.value === '0.2' ? 110 : 72,
      });
      if (!track.checked) await post('/api/untrack', { label });
      lastData = d;
      draw();
      const ms = (performance.now() - t0).toFixed(0);
      const renamed = d.now_called !== label && !label.startsWith('#');
      info.innerHTML = `${names[label] || label}: #${d.index} · ${d.energy_ev.toFixed(3)} eV · occ ${d.occupation.toFixed(1)} · ${d.method}<br>` +
        (renamed ? `<span class="warn">tracked orbital is now ${d.now_called} (rank changed; overlap ${d.overlap})</span><br>` : `overlap with previous frame ${d.overlap}<br>`) +
        `grid ${d.grid.shape.join('×')} · ${d.seconds_grid * 1000 | 0}+${d.seconds_mesh * 1000 | 0} ms server · ${ms} ms total`;
      ui.emit('orbital', d);
      if (second && second !== label) {
        secondData = await fetchOrbital(second);
        draw();
        await pairReport();
      }
      highlight();
    } catch (e) { ui.error(e); } finally {
      inflight = false;
      if (queued) { queued = false; show(current!); }
    }
  }
  function draw() {
    if (!lastData) return;
    viewer.setSurface(lastData, { opacity: parseFloat(opacity.value), wire: wire.checked });
    if (secondData) viewer.setSurface(secondData, { opacity: parseFloat(opacity.value), wire: wire.checked, keep: true, posColor: 0x22c55e, negColor: 0xfacc15 });
  }
  const fetchOrbital = (label: string) => post('/api/orbital', {
    molecule: core.toJSON(), method: core.method, solvent: core.solvent, label,
    iso: parseFloat(iso.value), spacing: parseFloat(quality.value), recompute: false,
    max_points: quality.value === '0.2' ? 110 : 72,
  });
  // second orbital: drawn green/yellow on top of the first; if one is filled and the other empty,
  // report the donor -> acceptor coupling (NBO-style E(2) proxy on the GFN2 wavefunction)
  async function showSecond(label: string): Promise<void> {
    if (!current) return show(label);
    second = label;
    try {
      secondData = await fetchOrbital(label);
      draw();
      await pairReport();
      highlight();
    } catch (e) { ui.error(e); }
  }
  const nameOf = (label: string | null) => names[label!] || label!;
  async function pairReport() {
    pairInfo.innerHTML = '';
    if (!lastData || !secondData) return;
    const a = { label: current!, d: lastData }, b = { label: second!, d: secondData };
    const filled = (x: { d: any }) => x.d.occupation > 1;
    if (filled(a) === filled(b)) {
      pairInfo.innerHTML = `<span class="muted">${nameOf(current)} (blue/red) + ${nameOf(second)} (green/yellow). Pick one filled and one empty orbital for a donor→acceptor number.</span>`;
      return;
    }
    const [don, acc] = filled(a) ? [a, b] : [b, a];
    try {
      const r = await post('/api/donor_acceptor', { donor: don.label, acceptor: acc.label });
      pairInfo.innerHTML = `<b>${nameOf(don.label)} → ${nameOf(acc.label)}</b>: E(2) ≈ ${r.E2_kcal.toFixed(2)} kcal/mol · |F| ${Math.abs(r.F_da_kcal).toFixed(1)} kcal/mol · gap ${(r.e_acceptor_ev - r.e_donor_ev).toFixed(2)} eV<br><span class="muted">${r.method}</span>`;
    } catch (e) { ui.error(e); }
  }
  function highlight() {
    for (const tr of [...table.querySelectorAll<HTMLElement>('tr[data-label]'), ...iboList.querySelectorAll<HTMLElement>('tr[data-label]')]) {
      tr.classList.toggle('sel', tr.dataset.label === current);
      tr.classList.toggle('sel2', tr.dataset.label === second);
    }
  }
  function renderTable(sp: any) {
    table.innerHTML = '';
    if (!sp) { table.append(h('div', { class: 'faint' }, 'No orbitals yet. GFN TS computes them, or:'), row(btn('Compute orbitals', () => ctx.singlepoint(), 'GFN2-xTB single point at the current geometry (milliseconds).'))); return; }
    const t = h('table', { class: 't' }, h('tr', {}, h('th', {}, 'Orbital'), h('th', {}, '#'), h('th', {}, 'eV'), h('th', {}, 'Occ.')));
    for (const o of [...sp.orbitals].reverse()) {
      t.append(h('tr', { class: 'click', 'data-label': o.label, onclick: () => show(o.label) },
        h('td', {}, o.label), h('td', {}, o.index), h('td', {}, o.energy_ev.toFixed(3)), h('td', {}, o.occupation.toFixed(1))));
    }
    table.append(t, h('div', { class: 'faint' }, `HOMO–LUMO gap ${sp.gap_ev?.toFixed(3)} eV · ${sp.method}`));
    highlight();
  }
  ui.on('sp', renderTable);
  // IBOs
  const names: Record<string, string> = {}; // label -> display name (σ(C1–N2), σ*(…), n(N2))
  const clearSecond = () => { second = null; secondData = null; pairInfo.innerHTML = ''; };
  const iboRow = (label: string, cells: any[], title = '') => h('tr', { class: 'click', 'data-label': label, title, onclick: () => { clearSecond(); show(label); } },
    ...cells.map((c) => h('td', {}, c)),
    h('td', {}, h('button', { class: 'mini', title: 'add as a second orbital (green/yellow), e.g. the acceptor next to a donor', onclick: (e: Event) => { e.stopPropagation(); showSecond(label); } }, '+')));
  let iboOpen = false; // once open, the list follows the selection
  async function listIBOs({ all = false }: { all?: boolean } = {}): Promise<void> {
    iboOpen = true;
    const sel = core.selectionOrdered();
    try {
      if (!all && !(sel.length === 1 || sel.length === 2)) {
        iboList.innerHTML = '';
        iboList.append(h('div', { class: 'muted' },
          sel.length ? `${sel.length} atoms selected. Select one bond (click it) or one atom to list its orbitals.`
            : 'Click a bond (or one atom) to list its σ/π, σ*/π* and lone pairs. The list follows your selection.'),
        row(btn('List all IBOs', () => listIBOs({ all: true }), 'every localised orbital in the molecule'), btn('Close', () => { iboOpen = false; iboList.innerHTML = ''; })));
        return;
      }
      iboList.innerHTML = '';
      if (!all) {
        const d = await post('/api/bond_orbitals', { molecule: core.toJSON(), atoms: sel, method: core.method, solvent: core.solvent });
        const what = sel.map((i) => core.mol.atoms[i].el + (i + 1)).join('–');
        const t = h('table', { class: 't' }, h('tr', {}, h('th', {}, 'orbital'), h('th', {}, 'eV'), h('th', {}, 'polarisation'), h('th', {})));
        for (const o of d.orbitals) {
          names[o.label] = o.name;
          t.append(iboRow(o.label, [o.name, o.energy_ev.toFixed(2), o.pol.map((x: number) => x.toFixed(2)).join(' / ')],
            o.occupied ? 'filled (bond or lone pair): click to show' : 'empty antibond: click to show'));
        }
        if (!d.orbitals.length) t.append(h('tr', {}, h('td', { colspan: 4, class: 'muted' }, 'no two-centre bond here (partial bond, 3-centre or not bonded)')));
        iboList.append(h('div', {}, h('b', {}, what), h('span', { class: 'muted' }, sel.length === 2 ? ' bond orbitals' : ' lone pairs and bonds')), t,
          h('div', { class: 'muted' }, `Click a row to show it; "+" adds it in green/yellow. A filled + empty pair gives an E(2) estimate. IBOs on ${d.method}; σ*/π* are built from the same two hybrids (NBO construction); energies are Fock diagonals.`));
        highlight();
        return;
      }
      const d = await post('/api/ibos', { molecule: core.toJSON(), method: core.method, solvent: core.solvent });
      const t = h('table', { class: 't' }, h('tr', {}, h('th', {}, 'IBO'), h('th', {}, 'character'), h('th', {}, 'top IAO charges'), h('th', {})));
      for (const o of d.ibos) {
        names[`IBO:${o.index}`] = o.label;
        t.append(iboRow(`IBO:${o.index}`, [o.index, o.label, o.top.map(([a, q]: [number, number]) => `${core.mol.atoms[a].el}${a + 1}:${q.toFixed(2)}`).join(' ')]));
      }
      iboList.append(h('div', { class: 'muted' }, 'All IBOs. Click a bond (or one atom) to list just its orbitals.'), t,
        h('div', { class: 'muted' }, `Intrinsic bond orbitals (Knizia 2013) on ${d.method}: IAOs = orthogonalised GFN2 minimal basis, Pipek–Mezey-type p=4 localisation. Tracked across edits like canonical MOs.`));
      highlight();
    } catch (e) { ui.error(e); }
  }
  iso.oninput = () => { isoV.textContent = (+iso.value).toFixed(3); };
  iso.onchange = () => current && show(current, { recompute: false });
  opacity.oninput = draw;
  wire.onchange = draw;
  quality.onchange = () => current && show(current, { recompute: false });
  const liveUpdate = debounce(() => { if (liveOrb.checked && current && !core.streaming) show(current); }, 60);
  // Tab / Shift+Tab or Down / Up: step through the orbital list that holds the shown orbital
  // (the bond-orbital list if open, else the canonical MO table). Rapid presses coalesce in show().
  ui.on('key', (e: KeyboardEvent) => {
    const step = ({ Tab: e.shiftKey ? -1 : 1, ArrowDown: 1, ArrowUp: -1 } as Record<string, number>)[e.key];
    if (!step) return;
    const lists = [iboList, table].map((el) => [...el.querySelectorAll<HTMLElement>('tr[data-label]')]).filter((r) => r.length);
    const rows = lists.find((r) => r.some((tr) => tr.dataset.label === current)) || lists[0];
    if (!rows) return;
    e.preventDefault();
    const k = rows.findIndex((tr) => tr.dataset.label === current);
    const next = rows[k < 0 ? 0 : (k + step + rows.length) % rows.length];
    show(next.dataset.label!); // keeps the second (green/yellow) orbital, so donors can be tabbed against one acceptor
    next.scrollIntoView({ block: 'nearest' });
  });
  const relist = debounce(() => { if (iboOpen) listIBOs(); }, 80);
  core.on('select', relist);
  core.on('change', (d: any) => {
    if (d?.load) { iboOpen = false; }
    if (d?.load) { current = null; lastData = null; clearSecond(); iboList.innerHTML = ''; viewer.clearSurfaces(); post('/api/untrack', {}); info.textContent = ''; return; }
    if (d?.geometry || d?.topology) liveUpdate();
  });
  // after a job finishes, refresh the shown orbital
  ui.on('sp', () => { if (current && liveOrb.checked) show(current, { recompute: false }); });

  const display = h('details', { class: 'more' }, h('summary', {}, 'Display'),
    h('div', { class: 'field' }, h('span', {}, 'Isovalue'), h('div', { class: 'row' }, iso, isoV)),
    h('div', { class: 'field' }, h('span', {}, 'Opacity'), opacity),
    h('div', { class: 'field' }, h('span', {}, 'Grid'), quality),
    row(h('label', { title: 'Follow identity and phase across edits (maximum overlap)' }, track, 'Track'),
      h('label', { title: 'Redraw while editing' }, liveOrb, 'Live'), h('label', {}, wire, 'Mesh')));
  body.append(
    h('div', { class: 'tb-group seg' }, ...['HOMO-1', 'HOMO', 'LUMO', 'LUMO+1'].map((l) => btn(l, () => show(l))),
      btn('Hide', () => { current = null; clearSecond(); viewer.clearSurfaces(); info.textContent = ''; })),
    info, table,
    row(btn('Bond orbitals', () => listIBOs(), 'Localised (IBO) orbitals of the selected bond or atom: σ/π, σ*/π*, lone pairs. Once open, the list follows whatever you click.')),
    pairInfo, iboList, display,
  );
  renderTable(null);
};
