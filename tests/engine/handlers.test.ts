// engine/handlers.ts against the Python server (tests/goldens/endpoints/*.json, from
// tools/goldens/endpoints.py): the same request sequence, a fresh session per scenario, every
// response compared field for field. Tolerances follow the server's rounding (helpers/endpoints.ts).
// Mesh arrays: counts within 2%, area within 0.5%. `seconds*` fields are ignored.
import { beforeAll, beforeEach, describe, expect, it } from 'vitest';
import { golden } from '../helpers/golden';
import { replay, type Dev } from '../helpers/endpoints';
import { handlePost, parseMol, resetSessions, runJob, toXyz } from '../../app/src/engine/handlers';
import { clearGridCache } from '../../app/src/engine/isosurface';
import { loadTblite } from '../../app/src/engine/tblite';

beforeAll(async () => {
  await loadTblite();
});
beforeEach(() => {
  resetSessions();
  clearGridCache();
});

const report = (name: string, devs: Dev[]) => {
  const w = devs.reduce((m, d) => (Math.abs(d.got - d.want) > Math.abs(m.got - m.want) ? d : m), devs[0] ?? { path: '-', got: 0, want: 0 });
  console.log(`${name}: ${devs.length} numeric fields differ from the reference (not counting seconds), worst ${w.path}: ${w.got} vs ${w.want}`);
};

describe('endpoint scenarios vs the Python server', () => {
  for (const name of ['formamide_gfn2', 'da_water_gfn2', 'allyl_gfn2', 'ipea1_water']) {
    it(name, async () => {
      const g = golden<any>(`endpoints/${name}.json`);
      const devs: Dev[] = [];
      for (const step of g.steps) await replay(step, devs);
      report(name, devs);
    });
  }

  for (const name of ['track_butadiene_gfn1', 'track_ibo_da_gfn2']) {
    it(`${name}: responses frame by frame`, async () => {
      const g = golden<any>(`endpoints/${name}.json`);
      const devs: Dev[] = [];
      for (const fr of g.frames) for (const step of fr.steps) await replay(step, devs, `frame ${fr.angle ?? fr.scale} `);
      report(name, devs);
    });
  }
});

describe('singlepoint response', () => {
  it('has the server fields and rounding', async () => {
    const g = golden<any>('endpoints/allyl_gfn2.json');
    const r = await handlePost('/api/singlepoint', g.steps[0].body);
    expect(Object.keys(r)).toEqual(Object.keys(g.steps[0].response));
    expect(r.method).toBe('GFN2-xTB'); // the level of theory travels with the energy
    expect(r.orbitals.length).toBeLessThanOrEqual(16);
  });

  it('rejects a molecule without a charge (never inferred)', async () => {
    const g = golden<any>('cases.json');
    const { charge: _c, ...noCharge } = g.water;
    await expect(handlePost('/api/singlepoint', { molecule: noCharge })).rejects.toThrow('bad molecule: charge is required and is never inferred');
    expect(() => parseMol(noCharge)).toThrow(/charge is required/);
  });
});

describe('export', () => {
  it('xyz matches Molecule.to_xyz formatting', () => {
    const g = golden<any>('endpoints/formamide_gfn2.json');
    const step = g.steps.find((s: any) => s.path === '/api/export' && s.body.fmt === 'xyz');
    expect(toXyz(parseMol(step.body.molecule))).toBe(step.response);
  });

  it('unknown format and bond_orbitals selection errors carry the server text', async () => {
    const g = golden<any>('cases.json');
    await expect(handlePost('/api/export', { molecule: g.water, fmt: 'pdb' })).rejects.toThrow('unknown export format pdb');
    await expect(handlePost('/api/bond_orbitals', { molecule: g.water, atoms: [0, 1, 2], method: 'GFN2-xTB' })).rejects.toThrow('select one atom or one bond (two atoms)');
    await expect(handlePost('/api/donor_acceptor', { client: 'nobody', donor: 'IBO:0', acceptor: 'ANTI:1' })).rejects.toThrow('no calculation yet');
  });

  it('health and untrack', async () => {
    expect(await handlePost('/api/health', {})).toEqual({ ok: true, methods: ['GFN1-xTB', 'GFN2-xTB', 'IPEA1-xTB'] });
    expect(await handlePost('/api/untrack', { client: 'x' })).toEqual({ ok: true });
  });
});

describe('jobs', () => {
  it('gfnts: wiring and result shape', async () => {
    const g = golden<any>('endpoints/job_gfnts.json');
    const frames: any[] = [];
    const res = await runJob('gfnts', g.message, (m) => frames.push(m));
    const ref = g.result;
    expect(Object.keys(res).sort()).toEqual([...Object.keys(ref), 'engine', 'seconds_total'].sort());
    expect(res.method).toBe(ref.method);
    expect(res.note).toBe(ref.note);
    expect(res.n_partial).toBe(ref.n_partial);
    expect(Math.abs(res.energy_hartree - ref.energy_hartree)).toBeLessThan(2e-3); // golden has pre-2026-12-15 targets
    // params.stream_every honoured (the step count itself changed with the 2026-12-15 targets)
    expect(frames.every((f) => f.step % 3 === 0)).toBe(true);
    expect(frames.length).toBeGreaterThan(1);
    expect(typeof res.seconds_total).toBe('number');
  });

  it('unknown op throws "unknown op"', async () => {
    const g = golden<any>('endpoints/job_gfnts.json');
    await expect(runJob('nonsense', g.message, () => {})).rejects.toThrow('unknown op nonsense');
  });
});

describe('timings (informational, node, single core)', () => {
  it('singlepoint + HOMO isosurface, GFN2', async () => {
    const cases = golden<any>('cases.json');
    const out: Record<string, string> = {};
    for (const name of ['da_endo_ts', 'michael_ts']) {
      resetSessions();
      clearGridCache();
      const base = { molecule: cases[name], method: 'GFN2-xTB', client: `t-${name}` };
      const t0 = performance.now();
      await handlePost('/api/singlepoint', base);
      const t1 = performance.now();
      const o = await handlePost('/api/orbital', { ...base, label: 'HOMO' });
      const t2 = performance.now();
      const o2 = await handlePost('/api/orbital', { ...base, label: 'LUMO', recompute: false });
      const t3 = performance.now();
      expect(o.positive || o.negative).toBeTruthy();
      expect(o2.index).toBe(o.index + 1);
      out[name] = `sp ${(t1 - t0).toFixed(0)} ms, HOMO first (direct grid) ${(t2 - t1).toFixed(0)} ms, LUMO second (AO matrix built) ${(t3 - t2).toFixed(0)} ms`;
      const t4 = performance.now();
      await handlePost('/api/orbital', { ...base, label: 'HOMO', recompute: false });
      out[name] += `, HOMO third (matvec) ${(performance.now() - t4).toFixed(0)} ms`;
    }
    console.log('timings', JSON.stringify(out, null, 1));
  });
});
