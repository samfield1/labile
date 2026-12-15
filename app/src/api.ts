// THE seam between the UI and the compute engine. post(path, body) serves the interactive
// endpoints and job(op, body, onMsg) the long jobs; each goes to its own Web Worker instance of
// compute.worker.ts, so a running GFN TS does not block the orbital panel.
// Protocol in:  {id, kind: 'post'|'job', path?, op?, body}
// Protocol out: {id, type: 'frame'|'scanpoint'|..., ...} progress, {id, type: 'done', result}, {id, type: 'error', error, trace?}
export const clientId: string = Math.random().toString(36).slice(2);

type Msg = { id: number; type: string; [k: string]: any };
type Pending = { resolve: (v: any) => void; reject: (e: Error) => void; onMsg?: (d: Msg) => void };

class Channel {
  private worker: Worker | null = null;
  private pending = new Map<number, Pending>();
  constructor(private name: string) {}

  private get(): Worker {
    if (this.worker) return this.worker;
    const w = new Worker(new URL('./worker/compute.worker.ts', import.meta.url), { type: 'module', name: this.name });
    w.onmessage = (e: MessageEvent<Msg>) => {
      const d = e.data;
      const p = this.pending.get(d.id);
      if (!p) return;
      if (d.type === 'done') { this.pending.delete(d.id); p.resolve(d.result); }
      else if (d.type === 'error') {
        this.pending.delete(d.id);
        const err: Error & { trace?: string } = new Error(d.error);
        err.trace = d.trace;
        p.reject(err);
      } else p.onMsg?.(d);
    };
    const die = (why: string) => {
      if (this.worker !== w) return;
      const err = new Error(`compute worker (${this.name}) stopped: ${why}`);
      for (const p of this.pending.values()) p.reject(err);
      this.pending.clear();
      this.worker = null; // recreated on the next call
      w.terminate();
    };
    w.onerror = (e) => die(e.message || 'worker error');
    w.onmessageerror = () => die('unreadable message');
    this.worker = w;
    return w;
  }

  call(msg: Record<string, any>, onMsg?: (d: Msg) => void): Promise<any> {
    const id = ++seq;
    return new Promise((resolve, reject) => {
      this.pending.set(id, { resolve, reject, onMsg });
      try { this.get().postMessage({ id, ...msg }, transferables(msg.body)); }
      catch (e) { this.pending.delete(id); reject(e as Error); }
    });
  }
}

let seq = 0;
const postChannel = new Channel('labile-post');
const jobChannel = new Channel('labile-job');

// Typed arrays in a request move rather than copy. (Results are transferred by the worker.)
function transferables(body: any): Transferable[] {
  const out: Transferable[] = [];
  const seen = new Set<any>();
  const walk = (o: any, depth: number) => {
    if (!o || typeof o !== 'object' || depth > 4) return;
    if (ArrayBuffer.isView(o)) { if (!seen.has(o.buffer) && o.buffer instanceof ArrayBuffer) { seen.add(o.buffer); out.push(o.buffer); } return; }
    for (const v of Object.values(o)) walk(v, depth + 1);
  };
  walk(body, 0);
  return out;
}

export function post(path: string, body: Record<string, any> = {}): Promise<any> {
  return postChannel.call({ kind: 'post', path, body: { client: clientId, ...body } });
}

// The old server also served a few GETs; none survive, so this only reports that.
export async function get(path: string): Promise<any> {
  throw new Error(`not ported yet: GET ${path}`);
}

export function job(op: string, body: Record<string, any>, onMsg?: (d: Msg) => void): Promise<any> {
  return jobChannel.call({ kind: 'job', op, body: { client: clientId, ...body } }, onMsg);
}
