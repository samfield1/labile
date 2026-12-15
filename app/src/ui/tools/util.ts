// tiny DOM helpers shared by tool panels
export function h<K extends keyof HTMLElementTagNameMap>(tag: K, attrs?: Record<string, any> | null, ...kids: any[]): HTMLElementTagNameMap[K];
export function h(tag: string, attrs?: Record<string, any> | null, ...kids: any[]): HTMLElement;
export function h(tag: string, attrs: Record<string, any> | null = {}, ...kids: any[]): HTMLElement {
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
export const row = (...kids: any[]) => h('div', { class: 'row' }, ...kids);
export const btn = (text: string, onclick: (ev: MouseEvent) => void, title = '') => h('button', { onclick, title }, text);
export function debounce<A extends any[]>(fn: (...a: A) => void, ms: number) {
  let t: ReturnType<typeof setTimeout> | null = null;
  return (...a: A) => { clearTimeout(t!); t = setTimeout(() => fn(...a), ms); };
}
// Pauling bond order <-> length lives in core (setOrder/setDistance keep them coupled)
export { PAULING, paulingDistance, paulingOrder } from '../core';
export function download(name: string, text: string | Blob, mime = 'text/plain') {
  const a = document.createElement('a');
  a.href = typeof text === 'string' && text.startsWith('data:') ? text : URL.createObjectURL(new Blob([text], { type: mime }));
  a.download = name;
  a.click();
}
export function fmtE(hartree: number | null | undefined) { return hartree === null || hartree === undefined ? '—' : hartree.toFixed(6); }
