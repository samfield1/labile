// Path player: frames from Auto-TS scans, relaxed scans, IRC-lite, or a trajectory file (multi-frame
// XYZ from ORCA *_trj.xyz, xtb xtbopt.log, ...; energies read off each frame's comment line). Scrub,
// play, or click the plot; with
// Orbitals → live/track on, the shown orbital is followed frame to frame by overlap, so you watch
// one orbital change shape instead of an index changing hands (commitment 2).
import { h, row, btn } from './util.js';

export function mount(ctx, body) {
  const { core, ui } = ctx;
  let path = null; // {frames, energies, label, method, ts_index}
  const slider = h('input', { type: 'range', min: 0, max: 0, step: 1, value: 0 });
  const info = h('div', { class: 'mono' });
  const canvas = h('canvas', { class: 'plot', width: 600, height: 200 });
  let timer = null;
  function setPath(p) {
    path = p;
    slider.max = p.frames.length - 1;
    slider.value = p.ts_index ?? 0;
    show(+slider.value);
    plot();
    ui.status(`path loaded: ${p.frames.length} frames (${p.label})`);
    body.closest('details').open = true;
  }
  ctx.setPath = setPath;
  function show(k) {
    if (!path) return;
    core.setCoords(path.frames[k]);
    const e0 = Math.min(...path.energies);
    info.textContent = `${path.label} · frame ${k + 1}/${path.frames.length} · ΔE ${((path.energies[k] - e0) * 627.509).toFixed(2)} kcal/mol [${path.method}]`;
    plot(k);
  }
  function plot(cur = +slider.value) {
    const g = canvas.getContext('2d');
    g.clearRect(0, 0, canvas.width, canvas.height);
    if (!path) return;
    const E = path.energies.map((e) => (e - Math.min(...path.energies)) * 627.509);
    const max = Math.max(...E) || 1;
    const X = (k) => 20 + (k / Math.max(1, E.length - 1)) * (canvas.width - 40);
    const Y = (e) => canvas.height - 20 - (e / max) * (canvas.height - 40);
    g.strokeStyle = '#ffa31a'; g.lineWidth = 2; g.beginPath();
    E.forEach((e, k) => (k ? g.lineTo(X(k), Y(e)) : g.moveTo(X(k), Y(e)))); g.stroke();
    g.fillStyle = '#33ccff'; g.beginPath(); g.arc(X(cur), Y(E[cur]), 6, 0, 7); g.fill();
    g.fillStyle = '#d8dde6'; g.font = '18px monospace'; g.fillText(`ΔE ${max.toFixed(1)} kcal/mol (vs lowest)`, 24, 22);
    g.fillText(`${path.kind === 'opt' ? 'step' : 'frame'} ${cur + 1}/${E.length}`, canvas.width - 170, canvas.height - 4);
  }
  slider.oninput = () => show(+slider.value);
  const play = () => {
    if (timer) { clearInterval(timer); timer = null; return; }
    timer = setInterval(() => {
      if (!path) return;
      let k = +slider.value + 1;
      if (k >= path.frames.length) k = 0;
      slider.value = k;
      show(k);
    }, 250);
  };
  ui.on('profile', (prof) => {
    if (!prof?.length || !prof[0].coords) return;
    setPath({ frames: prof.map((p) => p.coords), energies: prof.map((p) => p.energy_hartree), label: 'auto-TS scan', method: core.method, ts_index: 0 });
  });
  const irc = async () => {
    try {
      const res = await ctx.run('irc', {}, 'IRC-lite');
      if (res?.frames) setPath({ frames: res.frames, energies: res.energies_hartree, label: 'IRC-lite', method: res.method, ts_index: res.ts_index });
    } catch (e) { ui.error(e); }
  };
  const flow = async () => {
    if (!path) return ui.status('load a path first (IRC-lite)', 'warn');
    try {
      ui.busy(true, 'IBO flow…');
      const ts = path.frames[path.ts_index ?? Math.floor(path.frames.length / 2)];
      const d = await ctx.post('/api/ibo_flow', { molecule: core.toJSON(), from: path.frames[0], to: path.frames[path.frames.length - 1], display: ts, method: core.method, solvent: core.solvent });
      const big = d.flow.filter((f) => f.moved > 0.25);
      ctx.viewer.setArrows(big.map((f) => ({ from: f.from, to: f.to, moved: f.moved, text: `${f.moved.toFixed(2)} e` })));
      flowInfo.innerHTML = big.map((f) => `${f.from_label} → ${f.to_label} (${f.moved.toFixed(2)} e)`).join('<br>') || 'no IBO moved more than 0.25 e';
      ui.log('electron flow (IBO, ' + d.method + '):\n  ' + big.map((f) => `${f.from_label} -> ${f.to_label} ${f.moved}`).join('\n  '));
    } catch (e) { ui.error(e); } finally { ui.busy(false); }
  };
  // ---- trajectory files ------------------------------------------------------------------------
  // Multi-frame XYZ. The energy on each comment line is taken as Hartree: ORCA 'E -1566.18',
  // xtb 'energy: -5.08', else the first float. Charge is explicit (xyz carries none).
  const trjFile = h('input', { type: 'file', accept: '.xyz,.log,.trj', style: 'display:none' });
  const trjCharge = h('input', { type: 'number', step: 1, value: 0, style: 'width:4em', title: 'charge of the structure in the trajectory (xyz files carry none)' });
  function parseFrames(text) {
    const L = text.split(/\r?\n/);
    const frames = [], energies = [], comments = [];
    for (let i = 0; i < L.length;) {
      const n = parseInt(L[i], 10);
      if (!(n > 0) || i + 1 + n >= L.length + 1) { i++; continue; }
      const com = L[i + 1] || '';
      const xyz = L.slice(i + 2, i + 2 + n).map((l) => l.trim().split(/\s+/));
      if (xyz.length < n || xyz.some((t) => t.length < 4 || t.slice(1, 4).some((v) => isNaN(+v)))) { i++; continue; }
      frames.push(xyz.map((t) => [+t[1], +t[2], +t[3]]));
      const m = com.match(/\bE\s+(-?\d+\.\d+)/) || com.match(/energy[:=]?\s*(-?\d+\.\d+)/i) || com.match(/(-?\d+\.\d{4,})/);
      energies.push(m ? +m[1] : NaN);
      comments.push(com);
      i += 2 + n;
    }
    return { frames, energies, comments, first: L.slice(0, 2 + (parseInt(L[0], 10) || 0)).join('\n') };
  }
  async function openTrajectory(name, text) {
    try {
      const t = parseFrames(text);
      if (!t.frames.length) throw new Error(`${name}: no XYZ frames found`);
      const charge = parseInt(trjCharge.value, 10) || 0;
      const m = await ctx.post('/api/load', { text: t.first, fmt: 'xyz', charge, title: name });
      core.setMolecule(m, { label: `trajectory ${name}` });
      ctx.viewer.fit?.();
      const prog = /ORCA/i.test(t.comments[0]) ? 'ORCA' : /xtb/i.test(t.comments[0]) ? 'xtb' : 'file';
      const haveE = t.energies.every((e) => !isNaN(e));
      setPath({ frames: t.frames, energies: haveE ? t.energies : t.frames.map(() => 0), label: name,
        method: haveE ? `energies from ${prog}; level as in that calculation` : 'no energies in file', ts_index: t.frames.length - 1, kind: 'opt' });
      ui.status(`${name}: ${t.frames.length} frames, charge ${charge}${haveE ? '' : ' (no energies on the comment lines)'}`);
    } catch (e) { ui.error(e); }
  }
  trjFile.onchange = async () => { const f = trjFile.files[0]; if (f) openTrajectory(f.name, await f.text()); trjFile.value = ''; };
  ctx.openTrajectory = openTrajectory;
  canvas.style.cursor = 'pointer';
  canvas.onclick = (e) => {
    if (!path) return;
    const r = canvas.getBoundingClientRect();
    const fx = ((e.clientX - r.left) / r.width * canvas.width - 20) / (canvas.width - 40);
    const k = Math.max(0, Math.min(path.frames.length - 1, Math.round(fx * (path.frames.length - 1))));
    slider.value = k; show(k);
  };

  const flowInfo = h('div', { class: 'mono' });
  body.append(
    row(btn('Open trajectory…', () => trjFile.click(), 'multi-frame XYZ: ORCA *_trj.xyz, xtb xtbopt.log, scans, IRCs; energies from the comment lines'),
      h('label', { class: 'muted' }, 'charge', trjCharge), trjFile),
    row(btn('Electron flow (IBO arrows)', flow, 'match IBOs between path ends; arrows where electron pairs move (Knizia–Klein, on GFN2)'), btn('Clear arrows', () => { ctx.viewer.setArrows([]); flowInfo.textContent = ''; })),
    flowInfo,
    row(btn('IRC-lite from TS', irc, 'downhill both ways along the imaginary mode (not a true IRC)'), btn('▶/❚❚', play), btn('TS frame', () => { if (path) { slider.value = path.ts_index ?? 0; show(+slider.value); } })),
    slider, info, canvas,
    h('div', { class: 'muted' }, 'Tip: open Orbitals, pick HOMO with track+live on, then scrub.'),
  );
}
