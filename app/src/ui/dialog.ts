// Modal dialogs. One at a time, in #modal. Buttons sit left-aligned (brand rule), primary first.
// Enter runs the primary action (except inside a textarea), Esc or Cancel closes.
import { h } from './tools/util';

const root = () => document.getElementById('modal')!;
let onKey: ((e: KeyboardEvent) => void) | null = null;

export function closeDialog() {
  root().classList.add('hidden');
  root().replaceChildren();
  if (onKey) { window.removeEventListener('keydown', onKey, true); onKey = null; }
}

// actions: [{ label, run, primary?, danger?, keepOpen? }]; a Cancel button is added unless cancel: false
export interface DialogAction { label: string; run?: () => any; primary?: boolean; danger?: boolean; keepOpen?: boolean }
export interface DialogOpts { title: string; body?: any[]; actions?: DialogAction[]; cancel?: string | false; width?: number | null }
export function dialog({ title, body = [], actions = [], cancel = 'Cancel', width = null }: DialogOpts) {
  closeDialog();
  const m = root();
  const buttons = actions.map((a) => h('button', {
    class: a.danger ? 'danger' : a.primary ? 'primary' : '',
    onclick: () => { if (!a.keepOpen) closeDialog(); a.run?.(); },
  }, a.label));
  if (cancel) buttons.push(h('button', { onclick: closeDialog }, cancel));
  m.replaceChildren(h('h3', {}, title), h('div', { class: 'dlg-body' }, ...body), h('div', { class: 'dlg-actions' }, ...buttons));
  m.style.width = width ? `${width}px` : '';
  m.classList.remove('hidden');
  const primary = actions.find((a) => a.primary || a.danger);
  onKey = (e: KeyboardEvent) => {
    if (e.key === 'Escape') { e.preventDefault(); e.stopPropagation(); closeDialog(); }
    if (e.key === 'Enter' && primary && (e.target as HTMLElement).tagName !== 'TEXTAREA' && !(e.target as HTMLElement).closest?.('button')) {
      e.preventDefault(); e.stopPropagation();
      if (!primary.keepOpen) closeDialog();
      primary.run?.();
    }
  };
  window.addEventListener('keydown', onKey, true);
  (m.querySelector<HTMLElement>('input, select, textarea') || m.querySelector<HTMLElement>('button.primary, button.danger'))?.focus();
  return m;
}
