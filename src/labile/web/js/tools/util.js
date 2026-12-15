// tiny DOM helpers shared by tool panels
export function h(tag, attrs = {}, ...kids) {
  const e = document.createElement(tag);
  for (const [k, val] of Object.entries(attrs || {})) {
    if (k.startsWith('on')) e.addEventListener(k.slice(2), val);
    else if (k === 'class') e.className = val;
    else if (k === 'html') e.innerHTML = val;
    else if (val !== undefined && val !== null && val !== false) e.setAttribute(k, val === true ? '' : val);
  }
  for (const kid of kids.flat()) if (kid !== null && kid !== undefined) e.append(kid.nodeType ? kid : document.createTextNode(String(kid)));
  return e;
}
export const row = (...kids) => h('div', { class: 'row' }, ...kids);
export const btn = (text, onclick, title = '') => h('button', { onclick, title }, text);
export function debounce(fn, ms) {
  let t = null;
  return (...a) => { clearTimeout(t); t = setTimeout(() => fn(...a), ms); };
}
// Pauling bond order <-> length lives in core.js (setOrder/setDistance keep them coupled)
export { PAULING, paulingDistance, paulingOrder } from '../core.js';
export function download(name, text, mime = 'text/plain') {
  const a = document.createElement('a');
  a.href = typeof text === 'string' && text.startsWith('data:') ? text : URL.createObjectURL(new Blob([text], { type: mime }));
  a.download = name;
  a.click();
}
export function fmtE(hartree) { return hartree === null || hartree === undefined ? '—' : hartree.toFixed(6); }
