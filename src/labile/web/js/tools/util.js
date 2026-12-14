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
// Pauling bond order <-> length, mirrors labile.tsclean (keep in sync; server is authoritative)
import { elementInfo } from '../core.js';
export const PAULING = { c: 0.5 }; // pooled partial-bond c; per-pair fits below mirror tsclean.PAIR_PARAMS
const PAIR = { 'C-N': [1.46, 0.51], 'N-N': [1.42, 0.76], 'H-N': [1.03, 0.31] };
function pairParams(elA, elB, order) {
  const key = [elA, elB].sort().join('-');
  const r1 = elementInfo(elA).r + elementInfo(elB).r;
  if (order >= 0.85) return [r1, 0.3];
  return PAIR[key] && PAULING.c === 0.5 ? PAIR[key] : [r1, PAULING.c];
}
export function paulingDistance(elA, elB, order) {
  const [r1, c] = pairParams(elA, elB, order);
  return r1 - c * Math.log(Math.max(order, 1e-3));
}
export function paulingOrder(elA, elB, d) {
  const [r1, c] = pairParams(elA, elB, 0.5);
  return Math.exp(-(d - r1) / c);
}
export function download(name, text, mime = 'text/plain') {
  const a = document.createElement('a');
  a.href = typeof text === 'string' && text.startsWith('data:') ? text : URL.createObjectURL(new Blob([text], { type: mime }));
  a.download = name;
  a.click();
}
export function fmtE(hartree) { return hartree === null || hartree === undefined ? '—' : hartree.toFixed(6); }
