// Thin client for the labile server.
export const clientId = Math.random().toString(36).slice(2);

export async function post(path, body = {}) {
  const r = await fetch(path, { method: 'POST', headers: { 'Content-Type': 'application/json' }, body: JSON.stringify({ client: clientId, ...body }) });
  const ct = r.headers.get('content-type') || '';
  const data = ct.includes('json') ? await r.json() : await r.text();
  if (!r.ok) throw new Error(typeof data === 'string' ? data : (data.error || JSON.stringify(data)));
  return data;
}
export async function get(path) {
  const r = await fetch(path);
  if (!r.ok) throw new Error(await r.text());
  return r.json();
}

// Long jobs over one websocket. job(op, body, onFrame) -> Promise<result>
let ws = null;
let pending = new Map();
let seq = 0;
function socket() {
  if (ws && ws.readyState <= 1) return ws;
  ws = new WebSocket(`ws://${location.host}/ws`);
  ws.onmessage = (e) => {
    const d = JSON.parse(e.data);
    const p = pending.get(d.id);
    if (!p) return;
    if (d.type === 'done') { pending.delete(d.id); p.resolve(d.result); }
    else if (d.type === 'error') { pending.delete(d.id); const err = new Error(d.error); err.trace = d.trace; p.reject(err); }
    else p.onMsg?.(d);
  };
  ws.onclose = () => { for (const p of pending.values()) p.reject(new Error('connection closed')); pending = new Map(); };
  return ws;
}
// GFN TS can run in the browser (tblite WebAssembly in a Web Worker) or on the server.
// labile.engine = 'wasm' | 'server'; the browser engine covers only 'gfnts' so far.
export const BROWSER_OPS = new Set(['gfnts']);
export function engine() { return localStorage.getItem('labile.engine') || 'wasm'; }
export function setEngine(v) { localStorage.setItem('labile.engine', v); }
let worker = null;
const wpending = new Map();
function tbWorker() {
  if (worker) return worker;
  worker = new Worker(new URL('./tbworker.js', import.meta.url), { type: 'module' });
  worker.onmessage = (e) => {
    const d = e.data;
    const p = wpending.get(d.id);
    if (!p) return;
    if (d.type === 'done') { wpending.delete(d.id); p.resolve(d.result); }
    else if (d.type === 'error') { wpending.delete(d.id); p.reject(new Error(d.error)); }
    else p.onMsg?.(d);
  };
  worker.onerror = (e) => {
    for (const p of wpending.values()) p.reject(new Error(`browser engine failed to load: ${e.message || 'worker error'}`));
    wpending.clear();
    worker = null;
  };
  return worker;
}

export function job(op, body, onMsg) {
  if (BROWSER_OPS.has(op) && engine() === 'wasm') {
    const id = ++seq;
    return new Promise((resolve, reject) => {
      wpending.set(id, { resolve, reject, onMsg });
      tbWorker().postMessage({ id, op, molecule: body.molecule, solvent: body.solvent });
    });
  }
  const s = socket();
  const id = ++seq;
  const msg = JSON.stringify({ op, id, ...body });
  return new Promise((resolve, reject) => {
    pending.set(id, { resolve, reject, onMsg });
    if (s.readyState === 1) s.send(msg); else s.addEventListener('open', () => s.send(msg), { once: true });
  });
}
