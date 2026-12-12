// Thin client for the lobile server.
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
export function job(op, body, onMsg) {
  const s = socket();
  const id = ++seq;
  const msg = JSON.stringify({ op, id, ...body });
  return new Promise((resolve, reject) => {
    pending.set(id, { resolve, reject, onMsg });
    if (s.readyState === 1) s.send(msg); else s.addEventListener('open', () => s.send(msg), { once: true });
  });
}
