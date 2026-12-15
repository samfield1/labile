// Example: the reaction, citation and method note of the example this session came from.
// The section is hidden in sessions that did not start from an example.
import { exampleMeta } from './io.js';
import { h } from './util.js';

export function mount(ctx, body, det) {
  const box = h('div', { class: 'ex-meta' });
  body.append(box);
  const show = (d) => {
    const items = exampleMeta(d);
    box.replaceChildren(...items);
    det.classList.toggle('hidden', !items.length);
  };
  ctx.ui.on('example', show);
  show(null);
}
