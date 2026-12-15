import { handlePost, runJob } from '../engine/handlers';

type Req = { id: number; kind: 'post' | 'job'; path?: string; op?: string; body: any };

// Collect ArrayBuffers of typed arrays in a result so they move instead of being copied.
function buffers(o: any, out: Set<ArrayBuffer>, depth = 0) {
  if (!o || typeof o !== 'object' || depth > 6) return;
  if (ArrayBuffer.isView(o)) { if (o.buffer instanceof ArrayBuffer) out.add(o.buffer); return; }
  for (const v of Object.values(o)) buffers(v, out, depth + 1);
}

self.onmessage = async (ev: MessageEvent<Req>) => {
  const { id, kind, path, op, body } = ev.data;
  try {
    let result: any;
    if (kind === 'post') result = await handlePost(path!, body);
    else result = await runJob(op!, body, (d: Record<string, any>) => (self as any).postMessage({ id, ...d }));
    const t = new Set<ArrayBuffer>();
    buffers(result, t);
    (self as any).postMessage({ id, type: 'done', result }, [...t]);
  } catch (e: any) {
    (self as any).postMessage({ id, type: 'error', error: String(e?.message || e), trace: e?.stack });
  }
};
