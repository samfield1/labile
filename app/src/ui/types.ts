// Shared UI types: the ctx object every tool and control scheme receives, actions, menu items.
import type { EditorCore } from './core';
import type { Viewer } from './viewer';

export type { Vec3, Atom, Bond, Molecule, Restraint } from './core';

/** A command shared by menus, toolbar and keys (ctx.actions[id]). */
export interface Action {
  label: string;
  key?: string;
  run: (...a: any[]) => any;
  enabled?: () => boolean;
  checked?: () => boolean;
}

type Maybe<T> = T | (() => T);

/** One menu entry (see menu.ts for the forms). */
export interface MenuItem {
  action?: string;
  label?: string;
  run?: (...a: any[]) => any;
  key?: string;
  checked?: Maybe<boolean | undefined>;
  disabled?: Maybe<boolean | undefined>;
  submenu?: () => MenuItem[];
  sep?: boolean;
  note?: string;
}

export interface MenuDef { label: string; items: Maybe<MenuItem[]> }

export interface Ui {
  status(msg: string, cls?: string): void;
  busy(on: boolean, text?: string): void;
  log(msg: string): void;
  logs: string[];
  _h: Record<string, Array<(...a: any[]) => void>>;
  on(ev: string, fn: (...a: any[]) => void): void;
  emit(ev: string, ...a: any[]): void;
  openModify: ((...a: any[]) => any) | null;
  error(e: any): void;
  setEnergy: (text: string) => void;
  [k: string]: any; // tools hang further members here (e.g. the orbital panel)
}

/** The object tools and schemes get. Members beyond these are attached by the tool modules. */
export interface Ctx {
  core: EditorCore;
  viewer: Viewer;
  ui: Ui;
  post: (path: string, body?: Record<string, any>) => Promise<any>;
  job: (op: string, body: Record<string, any>, onMsg?: (d: any) => void) => Promise<any>;
  scheme: any;
  actions: Record<string, Action>;
  closeMenus?: () => void;
  [k: string]: any;
}

export type ToolMount = (ctx: Ctx, body: HTMLElement, det: HTMLElement) => void;

declare global {
  interface Window { labile: Ctx }
}
