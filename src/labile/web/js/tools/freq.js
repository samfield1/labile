// Vibrations: list modes (imaginary as negative), animate one, displace along it (push a TS
// toward reactant or product: a poor man's IRC start).
import { h, row, btn } from './util.js';

export function mount(ctx, body) {
  const { core, ui, viewer } = ctx;
  const list = h('div');
  const amp = h('input', { type: 'range', min: 0.1, max: 1.5, step: 0.05, value: 0.6 });
  let data = null, sel = null;
  function render() {
    list.innerHTML = '';
    if (!data) { list.append(h('div', { class: 'muted' }, 'Compute → Frequencies (finite-difference GFN2 Hessian).')); return; }
    list.append(h('div', { class: data.n_imaginary === 1 ? 'ok' : 'warn' }, `${data.n_imaginary} imaginary mode(s) [${data.method}]${data.n_imaginary === 1 ? ': first-order saddle' : ''}`));
    const t = h('table', { class: 't' }, h('tr', {}, h('th', {}, 'mode'), h('th', {}, 'cm⁻¹')));
    data.wavenumbers.slice(0, data.modes.length).forEach((w, k) => {
      t.append(h('tr', { class: 'click' + (k === sel ? ' sel' : ''), onclick: () => { sel = k; viewer.animateMode(data.modes[k], parseFloat(amp.value)); render(); } },
        h('td', {}, k + 1), h('td', { class: w < 0 ? 'warn' : '' }, w < 0 ? `${(-w).toFixed(1)}i` : w.toFixed(1))));
    });
    list.append(t);
  }
  ui.on('freq', (f) => { data = f; sel = null; render(); });
  core.on('change', (d) => { if (d?.load || d?.topology) { data = null; render(); } });
  const displace = (s) => {
    if (sel === null) return;
    viewer.animateMode(null);
    core.checkpoint('displace along mode');
    core.setCoords(core.coords().map((p, i) => p.map((x, d) => x + s * parseFloat(amp.value) * data.modes[sel][i][d])));
  };
  body.append(
    row(h('label', {}, 'amplitude', amp)),
    row(btn('Stop', () => { viewer.animateMode(null); sel = null; render(); }), btn('Displace −', () => displace(-1)), btn('Displace +', () => displace(1))),
    list,
  );
  render();
}
