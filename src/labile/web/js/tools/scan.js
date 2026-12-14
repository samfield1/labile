// Scan: relaxed scan of the selected bond (or all partial bonds) in distance or order; plots
// energy vs coordinate, click a point to load that geometry. Also shows the Auto-TS profile.
import { h, row, btn } from './util.js';

export function mount(ctx, body) {
  const { core, ui } = ctx;
  const canvas = h('canvas', { class: 'plot', width: 600, height: 240 });
  const from = h('input', { type: 'number', step: 0.05, value: 3.0 });
  const to = h('input', { type: 'number', step: 0.05, value: 1.6 });
  const n = h('input', { type: 'number', step: 1, value: 12, style: 'width:50px' });
  const kind = h('select', {}, h('option', { value: 'distances' }, 'distance (Å)'), h('option', { value: 'orders' }, 'bond order (Pauling)'));
  const which = h('select', {}, h('option', { value: 'sel' }, 'selected pair'), h('option', { value: 'partial' }, 'all partial bonds'));
  let points = [];
  function pairs() {
    if (which.value === 'sel') {
      const s = core.selectionOrdered();
      if (s.length !== 2) throw new Error('select exactly two atoms');
      return [s];
    }
    const p = core.mol.bonds.filter((b) => b.order < 0.85).map((b) => [b.i, b.j]);
    if (!p.length) throw new Error('no partial bonds');
    return p;
  }
  function plot(pts, xlabel = '') {
    const g = canvas.getContext('2d');
    g.clearRect(0, 0, canvas.width, canvas.height);
    if (pts.length < 2) return;
    const xs = pts.map((p) => p.x), ys = pts.map((p) => p.e);
    const [x0, x1] = [Math.min(...xs), Math.max(...xs)], [y0, y1] = [Math.min(...ys), Math.max(...ys)];
    const X = (x) => 40 + ((x - x0) / (x1 - x0 || 1)) * (canvas.width - 60);
    const Y = (y) => canvas.height - 30 - ((y - y0) / (y1 - y0 || 1)) * (canvas.height - 50);
    g.strokeStyle = '#ffa31a'; g.lineWidth = 2; g.beginPath();
    pts.forEach((p, k) => (k ? g.lineTo(X(p.x), Y(p.e)) : g.moveTo(X(p.x), Y(p.e))));
    g.stroke();
    g.fillStyle = '#d8dde6'; g.font = '20px monospace';
    pts.forEach((p) => g.fillRect(X(p.x) - 3, Y(p.e) - 3, 6, 6));
    g.fillText(`${(y1 - y0).toFixed(1)} kcal/mol span`, 50, 24);
    g.fillText(xlabel, canvas.width - 260, canvas.height - 6);
    canvas._map = pts.map((p) => [X(p.x), Y(p.e), p]);
  }
  canvas.onclick = (e) => {
    if (!canvas._map) return;
    const r = canvas.getBoundingClientRect();
    const x = ((e.clientX - r.left) / r.width) * canvas.width;
    let best = null;
    for (const [px, , p] of canvas._map) if (!best || Math.abs(px - x) < Math.abs(best[0] - x)) best = [px, p];
    if (best?.[1].coords) { core.checkpoint('scan point'); core.setCoords(best[1].coords); ui.status(`scan point x=${best[1].x}`); }
  };
  ui.on('scanpoint', (d) => {
    points.push({ x: Array.isArray(d.x) ? d.x[0] : d.x, e: d.energy_hartree * 627.509, coords: d.coords });
    const e0 = Math.min(...points.map((p) => p.e));
    plot(points.map((p) => ({ ...p, e: p.e - e0 })), kind.value);
  });
  ui.on('profile', (prof) => {
    const pts = prof.map((p) => ({ x: p.distances[0], e: p.energy_hartree * 627.509 }));
    const e0 = Math.min(...pts.map((p) => p.e));
    plot(pts.map((p) => ({ ...p, e: p.e - e0 })), 'auto-TS scan: first partial bond (Å)');
  });
  const go = async () => {
    try {
      const ps = pairs();
      const N = parseInt(n.value, 10);
      const vals = Array.from({ length: N }, (_, k) => +from.value + ((+to.value - +from.value) * k) / (N - 1));
      points = [];
      const extra = { pairs: ps };
      extra[kind.value] = vals;
      await ctx.run('scan', extra, 'scan');
    } catch (e) { ui.error(e); }
  };
  body.append(row(which, kind), row(h('label', {}, 'from', from), h('label', {}, 'to', to), h('label', {}, 'n', n)), row(btn('Run scan', go)), canvas,
    h('div', { class: 'muted' }, 'Energies relative to the scan minimum, kcal/mol, method of the Compute panel. Click a point to load it.'));
}
