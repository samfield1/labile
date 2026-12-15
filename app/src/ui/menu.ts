// Menu bar with the behaviour people expect from a desktop application: click a title to open,
// slide across to switch menus while one is open, hover a ▸ item for its submenu, Esc or a click
// outside closes. Items are built when a menu opens, so check marks and lists (examples,
// sessions) are always current.
//
// An item is one of
//   { action: 'id' }                       label, shortcut and run come from ctx.actions[id]
//   { label, run, key?, checked?, disabled? }   checked/disabled may be functions
//   { label, submenu: () => [items] }
//   { sep: true } | { note: 'text' }
import { h } from './tools/util';
import type { Ctx, MenuItem, MenuDef } from './types';

export function menubar(ctx: Ctx, nav: HTMLElement, menus: MenuDef[]) {
  let openTop: HTMLElement | null = null;
  const layers: HTMLElement[] = []; // open menu elements, top level first

  const closeFrom = (depth: number) => { while (layers.length > depth) layers.pop()!.remove(); };
  const closeAll = () => { closeFrom(0); openTop?.classList.remove('open'); openTop = null; };
  ctx.closeMenus = closeAll;

  const val = <T>(v: T | (() => T)): T => (typeof v === 'function' ? (v as () => T)() : v);
  function resolve(it: MenuItem): MenuItem {
    if (!it.action) return it;
    const a = ctx.actions[it.action];
    if (!a) return { label: it.action, disabled: true };
    return { label: a.label, key: a.key, run: a.run, disabled: a.enabled ? () => !a.enabled!() : false, checked: a.checked, ...it };
  }

  function build(items: MenuItem[] | (() => MenuItem[]), depth: number, x: number, y: number) {
    closeFrom(depth);
    const m = h('div', { class: 'menu', role: 'menu' });
    for (const raw of val(items)) {
      if (raw.sep) { m.append(h('div', { class: 'menu-sep' })); continue; }
      if (raw.note) { m.append(h('div', { class: 'menu-note' }, raw.note)); continue; }
      const it = resolve(raw);
      const checked = val(it.checked);
      const el = h('div', { class: 'menu-item' + (val(it.disabled) ? ' disabled' : ''), role: 'menuitem' },
        h('span', { class: 'mk' }, checked ? '✓' : ''),
        h('span', { class: 'lbl' }, it.label ?? ''),
        it.submenu ? h('span', { class: 'arrow' }, '▸') : (it.key ? h('span', { class: 'key' }, it.key) : null));
      if (it.submenu) {
        const openSub = () => {
          [...m.children].forEach((c) => c.classList.toggle('open', c === el));
          const r = el.getBoundingClientRect();
          build(it.submenu!, depth + 1, r.right - 2, r.top - 5);
        };
        el.addEventListener('mouseenter', openSub);
        el.addEventListener('click', openSub);
      } else {
        el.addEventListener('mouseenter', () => { closeFrom(depth + 1); [...m.children].forEach((c) => c.classList.remove('open')); });
        el.addEventListener('click', () => { closeAll(); it.run?.(); });
      }
      m.append(el);
    }
    document.body.append(m);
    // keep on screen
    const r = m.getBoundingClientRect();
    m.style.left = `${Math.max(0, Math.min(x, innerWidth - r.width - 4))}px`;
    m.style.top = `${Math.max(0, Math.min(y, innerHeight - r.height - 4))}px`;
    layers.push(m);
    return m;
  }

  for (const menu of menus) {
    const b = h('button', { class: 'menu-top', 'aria-haspopup': 'true' }, menu.label);
    const open = () => {
      closeAll();
      openTop = b;
      b.classList.add('open');
      const r = b.getBoundingClientRect();
      build(menu.items, 0, r.left, r.bottom);
    };
    b.addEventListener('mousedown', (e) => { e.preventDefault(); if (openTop === b) closeAll(); else open(); });
    b.addEventListener('mouseenter', () => { if (openTop && openTop !== b) open(); });
    nav.append(b);
  }
  document.addEventListener('mousedown', (e) => {
    if (!openTop) return;
    if (layers.some((l) => l.contains(e.target as Node)) || nav.contains(e.target as Node)) return;
    closeAll();
  });
  window.addEventListener('keydown', (e) => { if (e.key === 'Escape' && openTop) { e.stopPropagation(); closeAll(); } }, true);
  window.addEventListener('blur', closeAll);
  window.addEventListener('resize', closeAll);
}

// "Ctrl+Shift+S" style string for a keydown event, to match action shortcuts
export function comboOf(e: KeyboardEvent): string {
  const k = e.key.length === 1 ? e.key.toUpperCase() : e.key;
  return [(e.ctrlKey || e.metaKey) && 'Ctrl', e.altKey && 'Alt', e.shiftKey && e.key.length > 1 && 'Shift', e.shiftKey && e.key.length === 1 && /[A-Z]/i.test(e.key) && 'Shift', k]
    .filter(Boolean).join('+');
}
