// Orbitals: frontier list from the last single point; click to draw. "Track" keeps the same
// orbital (by maximum overlap) and the same phase while you edit: the label you clicked follows
// the orbital, and the panel says when its rank changed (an avoided crossing), instead of the
// lobes silently swapping. That is lobile commitment 2.
import { h, row, btn, debounce } from './util.js';

export function mount(ctx, body) {
  const { core, post, ui, viewer } = ctx;
  const table = h('div');
  const info = h('div', { class: 'mono' });
  const iso = h('input', { type: 'range', min: 0.01, max: 0.15, step: 0.005, value: 0.05 });
  const isoV = h('span', { class: 'mono' }, '0.050');
  const opacity = h('input', { type: 'range', min: 0.2, max: 1, step: 0.05, value: 0.75 });
  const quality = h('select', {}, h('option', { value: '0.45' }, 'draft'), h('option', { value: '0.3', selected: true }, 'normal'), h('option', { value: '0.2' }, 'fine'));
  const track = h('input', { type: 'checkbox', checked: true });
  const liveOrb = h('input', { type: 'checkbox', checked: true });
  const wire = h('input', { type: 'checkbox' });
  let current = null; // label being shown
  let lastData = null;
  let inflight = false, queued = false;

  async function show(label, { recompute = true } = {}) {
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
      info.innerHTML = `${label}: #${d.index} · ${d.energy_ev.toFixed(3)} eV · occ ${d.occupation.toFixed(1)} · ${d.method}<br>` +
        (renamed ? `<span class="warn">tracked orbital is now ${d.now_called} (rank changed; overlap ${d.overlap})</span><br>` : `overlap with previous frame ${d.overlap}<br>`) +
        `grid ${d.grid.shape.join('×')} · ${d.seconds_grid * 1000 | 0}+${d.seconds_mesh * 1000 | 0} ms server · ${ms} ms total`;
      ui.emit('orbital', d);
      highlight();
    } catch (e) { ui.error(e); } finally {
      inflight = false;
      if (queued) { queued = false; show(current); }
    }
  }
  function draw() {
    if (!lastData) return;
    viewer.setSurface(lastData, { opacity: parseFloat(opacity.value), wire: wire.checked });
  }
  function highlight() {
    for (const tr of table.querySelectorAll('tr[data-label]')) tr.classList.toggle('sel', tr.dataset.label === current);
  }
  function renderTable(sp) {
    table.innerHTML = '';
    if (!sp) { table.append(h('div', { class: 'muted' }, 'Run a single point (E) to list orbitals.')); return; }
    const t = h('table', { class: 't' }, h('tr', {}, h('th', {}, 'orbital'), h('th', {}, '#'), h('th', {}, 'eV'), h('th', {}, 'occ')));
    for (const o of [...sp.orbitals].reverse()) {
      t.append(h('tr', { class: 'click', 'data-label': o.label, onclick: () => show(o.label) },
        h('td', {}, o.label), h('td', {}, o.index), h('td', {}, o.energy_ev.toFixed(3)), h('td', {}, o.occupation.toFixed(1))));
    }
    table.append(t, h('div', { class: 'muted' }, `gap ${sp.gap_ev?.toFixed(3)} eV · ${sp.method}`));
    highlight();
  }
  ui.on('sp', renderTable);
  // IBOs
  const iboList = h('div');
  async function listIBOs() {
    try {
      const d = await post('/api/ibos', { molecule: core.toJSON(), method: core.method, solvent: core.solvent });
      iboList.innerHTML = '';
      const t = h('table', { class: 't' }, h('tr', {}, h('th', {}, 'IBO'), h('th', {}, 'character'), h('th', {}, 'top IAO charges')));
      for (const o of d.ibos) {
        t.append(h('tr', { class: 'click', 'data-label': `IBO:${o.index}`, onclick: () => show(`IBO:${o.index}`) },
          h('td', {}, o.index), h('td', {}, o.label), h('td', {}, o.top.map(([a, q]) => `${core.mol.atoms[a].el}${a + 1}:${q.toFixed(2)}`).join(' '))));
      }
      iboList.append(t, h('div', { class: 'muted' }, `Intrinsic bond orbitals (Knizia 2013) on ${d.method}: IAOs = orthogonalised GFN2 minimal basis, Pipek–Mezey-type p=4 localisation. Click to draw; tracked across edits like canonical MOs.`));
    } catch (e) { ui.error(e); }
  }
  iso.oninput = () => { isoV.textContent = (+iso.value).toFixed(3); };
  iso.onchange = () => current && show(current, { recompute: false });
  opacity.oninput = draw;
  wire.onchange = draw;
  quality.onchange = () => current && show(current, { recompute: false });
  const liveUpdate = debounce(() => { if (liveOrb.checked && current && !core.streaming) show(current); }, 60);
  core.on('change', (d) => {
    if (d?.load) { current = null; lastData = null; viewer.clearSurfaces(); post('/api/untrack', {}); info.textContent = ''; return; }
    if (d?.geometry || d?.topology) liveUpdate();
  });
  // after a job finishes, refresh the shown orbital
  ui.on('sp', () => { if (current && liveOrb.checked) show(current, { recompute: false }); });

  body.append(
    row(...['HOMO-1', 'HOMO', 'LUMO', 'LUMO+1'].map((l) => btn(l, () => show(l))), btn('Hide', () => { current = null; viewer.clearSurfaces(); info.textContent = ''; })),
    row(h('label', {}, 'iso', iso), isoV),
    row(h('label', {}, 'opacity', opacity)),
    row(h('label', {}, 'grid', quality), h('label', { title: 'follow identity and phase across edits' }, track, 'track'), h('label', { title: 'redraw while editing' }, liveOrb, 'live'), h('label', {}, wire, 'mesh')),
    info, table,
    row(btn('IBOs (bond orbitals)', listIBOs, 'localised orbitals: bonds and lone pairs, IboView-style')),
    iboList,
    row(btn('Export Molden', async () => {
      try { const text = await post('/api/export', { molecule: core.toJSON(), fmt: 'molden', method: core.method }); const { download } = await import('./util.js'); download('lobile.molden', text); } catch (e) { ui.error(e); }
    }, 'GFN2 orbitals in Molden format: open in IboView, Multiwfn, Avogadro, IQmol')),
  );
  renderTable(null);
}
