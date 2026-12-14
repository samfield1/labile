// View options: style, labels, axis views, background, screenshot.
import { h, row, btn, download } from './util.js';

export function mount(ctx, body) {
  const { viewer } = ctx;
  const style = h('select', {}, ...['ballstick', 'licorice', 'spacefill', 'wire'].map((s) => h('option', { value: s }, s)));
  style.onchange = () => { viewer.style = style.value; viewer.rebuild(); };
  const toggles = Object.keys(viewer.showLabels).map((k) => {
    const c = h('input', { type: 'checkbox' });
    c.checked = viewer.showLabels[k];
    c.onchange = () => { viewer.showLabels[k] = c.checked; viewer.rebuild(); };
    return h('label', {}, c, k);
  });
  const bg = h('select', {}, h('option', { value: '0x1b1e24' }, 'dark'), h('option', { value: '0xffffff' }, 'white'), h('option', { value: '0x000000' }, 'black'));
  bg.onchange = () => viewer.renderer.setClearColor(parseInt(bg.value, 16));
  body.append(
    row(h('label', {}, 'style', style), h('label', {}, 'bg', bg)),
    row(...toggles),
    row(btn('Fit', () => viewer.fit()), btn('X', () => viewer.viewAlong('x')), btn('Y', () => viewer.viewAlong('y')), btn('Z', () => viewer.viewAlong('z'))),
    row(btn('Screenshot PNG', () => download('labile.png', viewer.screenshot()))),
  );
}
