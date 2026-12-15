// Input files for the DFT engines. Pure functions of a molecule ({atoms, bonds, charge, mult})
// so they run anywhere, including a static build with no server.
//
// Defaults (decided 2026-12-14):
//   ORCA      wB97X-3c, OptTS Freq for a structure with partial bonds, Opt Freq otherwise.
//             Range-separated hybrid, so barriers suffer less self-interaction error than
//             r2SCAN-3c; still cheap thanks to its vDZP basis (Mueller, Hansen, Grimme,
//             J. Chem. Phys. 2023, 158, 014103).
//   Gaussian  wB97XD/def2SVP, opt=(ts,calcfc,noeigentest) freq or opt freq. No 3c composites in
//             Gaussian; this is the nearest equivalent.
// The partial bonds are how a labile TS sketch carries into DFT: their atoms become ORCA's
// TS_Active_Atoms, so OptTS follows the mode that forms and breaks the bonds that were drawn.
// Charge and multiplicity always come from the structure.
import { PARTIAL_HI } from './core';
import type { Molecule, Bond } from './core';

/** The part of a molecule the input writers read. */
export type MolLike = Pick<Molecule, 'atoms' | 'bonds' | 'charge' | 'mult'>;
export interface InputOpts { name?: string; solvent?: string | null; method?: string; resources?: boolean; nprocs?: number | string; maxcore?: number | string; mem?: string }

// resources: whether cores and memory go in the file. ORCA reads them only from the input (no
// command-line or environment override), so they default on there. Gaussian 16 takes them from
// the command line (g16 -p=... -m=...) or GAUSS_PDEF/GAUSS_MDEF, so they default off.
export const DEFAULTS: { orca: Required<Omit<InputOpts, 'name' | 'solvent' | 'mem'>>; gaussian: Required<Omit<InputOpts, 'name' | 'solvent' | 'maxcore'>> } = {
  orca: { method: 'wB97X-3c', resources: true, nprocs: 8, maxcore: 3000 },
  gaussian: { method: 'wB97XD/def2SVP', resources: false, nprocs: 8, mem: '24GB' },
};

// labile solvent name -> ORCA CPCM name, Gaussian SMD name
const SOLVENTS: Record<string, string[]> = {
  water: ['water', 'Water'], acetonitrile: ['acetonitrile', 'Acetonitrile'], methanol: ['methanol', 'Methanol'],
  dmso: ['DMSO', 'DiMethylSulfoxide'], thf: ['THF', 'TetraHydroFuran'], toluene: ['toluene', 'Toluene'],
  dichloromethane: ['CH2Cl2', 'Dichloromethane'], chloroform: ['chloroform', 'Chloroform'],
  benzene: ['benzene', 'Benzene'], acetone: ['acetone', 'Acetone'], dmf: ['DMF', 'N,N-DiMethylFormamide'],
};

export const partialBonds = (mol: MolLike): Bond[] => mol.bonds.filter((b) => b.order > 0 && b.order < PARTIAL_HI);
export const isTS = (mol: MolLike) => partialBonds(mol).length > 0;

const coordLines = (mol: MolLike, indent: string) => mol.atoms.map((a) =>
  `${indent}${a.el.padEnd(2)} ${a.x.toFixed(6).padStart(12)} ${a.y.toFixed(6).padStart(12)} ${a.z.toFixed(6).padStart(12)}`);

function provenance(mol: MolLike, name: string, cmt: string) {
  const pb = partialBonds(mol);
  const out = [`${cmt} ${name} - written by labile`];
  if (pb.length) {
    out.push(`${cmt} TS guess. Partial bonds (1-based): ` + pb.map((b) => `${mol.atoms[b.i].el}${b.i + 1}-${mol.atoms[b.j].el}${b.j + 1} ${b.order.toFixed(2)}`).join(', '));
    out.push(`${cmt} Check for exactly one imaginary frequency along these bonds.`);
  } else out.push(`${cmt} Minimum (no partial bonds).`);
  out.push(`${cmt} Quote barriers from a higher-level single point on the optimized geometry.`);
  return out;
}

export function orcaInput(mol: MolLike, { name = 'labile', solvent = null, ...opt }: InputOpts = {}) {
  const o: any = { ...DEFAULTS.orca, ...Object.fromEntries(Object.entries(opt).filter(([, v]) => v !== undefined && v !== '')) };
  const ts = isTS(mol);
  const kw = [o.method, ts ? 'OptTS' : 'Opt', 'Freq'];
  if (solvent) kw.push(`CPCM(${SOLVENTS[solvent]?.[0] ?? solvent})`);
  const out = [...provenance(mol, name, '#'), `! ${kw.join(' ')}`];
  if (o.resources) out.push(`%pal nprocs ${o.nprocs} end`, `%maxcore ${o.maxcore}`);
  if (ts) {
    const active = [...new Set(partialBonds(mol).flatMap((b) => [b.i, b.j]))].sort((a, b) => a - b);
    out.push('%geom', '  Calc_Hess true', `  TS_Active_Atoms { ${active.join(' ')} } end  # 0-based`, '  TS_Active_Atoms_Factor 1.5', 'end');
  }
  out.push(`* xyz ${mol.charge} ${mol.mult}`, ...coordLines(mol, '  '), '*', '');
  return out.join('\n');
}

export function gaussianInput(mol: MolLike, { name = 'labile', solvent = null, ...opt }: InputOpts = {}) {
  const o: any = { ...DEFAULTS.gaussian, ...Object.fromEntries(Object.entries(opt).filter(([, v]) => v !== undefined && v !== '')) };
  const ts = isTS(mol);
  let route = `# ${o.method} ${ts ? 'opt=(ts,calcfc,noeigentest,maxcycles=100)' : 'opt'} freq`;
  if (solvent) route += ` scrf=(smd,solvent=${SOLVENTS[solvent]?.[1] ?? solvent})`;
  const title = `${name} - labile ${ts ? 'TS guess' : 'minimum'}`;
  const link0 = o.resources ? [`%nprocshared=${o.nprocs}`, `%mem=${o.mem}`] : [];
  return [...provenance(mol, name, '!'), ...link0, `%chk=${name}.chk`, route, '', title, '',
    `${mol.charge} ${mol.mult}`, ...coordLines(mol, ' '), '', ''].join('\n');
}

export function xyzBlock(mol: MolLike, comment = '') {
  return [String(mol.atoms.length), comment.replace(/\n/g, ' '), ...coordLines(mol, '')].join('\n') + '\n';
}

export const safeName = (s?: string | null) => (s || 'labile').trim().replace(/[^\w.+-]+/g, '_').replace(/^_+|_+$/g, '') || 'labile';

// ---- minimal zip (stored, no compression) for exporting several inputs at once ---------------
const CRC = (() => { const t = new Uint32Array(256); for (let n = 0; n < 256; n++) { let c = n; for (let k = 0; k < 8; k++) c = c & 1 ? 0xedb88320 ^ (c >>> 1) : c >>> 1; t[n] = c >>> 0; } return t; })();
const crc32 = (b: Uint8Array) => { let c = 0xffffffff; for (const x of b) c = CRC[(c ^ x) & 0xff] ^ (c >>> 8); return (c ^ 0xffffffff) >>> 0; };

export function zip(files: Array<{ name: string; text: string }>) {
  const enc = new TextEncoder();
  const parts: Uint8Array[] = [];
  const central: Uint8Array[] = [];
  let off = 0;
  const now = new Date();
  const dosTime = (now.getHours() << 11) | (now.getMinutes() << 5) | (now.getSeconds() >> 1);
  const dosDate = ((now.getFullYear() - 1980) << 9) | ((now.getMonth() + 1) << 5) | now.getDate();
  for (const f of files) {
    const name = enc.encode(f.name);
    const data = enc.encode(f.text);
    const crc = crc32(data);
    const head = new DataView(new ArrayBuffer(30));
    head.setUint32(0, 0x04034b50, true); head.setUint16(4, 20, true); head.setUint16(6, 0x0800, true);
    head.setUint16(10, dosTime, true); head.setUint16(12, dosDate, true); head.setUint32(14, crc, true); head.setUint32(18, data.length, true); head.setUint32(22, data.length, true);
    head.setUint16(26, name.length, true);
    const cen = new DataView(new ArrayBuffer(46));
    cen.setUint32(0, 0x02014b50, true); cen.setUint16(4, 20, true); cen.setUint16(6, 20, true); cen.setUint16(8, 0x0800, true);
    cen.setUint16(12, dosTime, true); cen.setUint16(14, dosDate, true); cen.setUint32(16, crc, true); cen.setUint32(20, data.length, true); cen.setUint32(24, data.length, true);
    cen.setUint16(28, name.length, true); cen.setUint32(42, off, true);
    parts.push(new Uint8Array(head.buffer), name, data);
    central.push(new Uint8Array(cen.buffer), name);
    off += 30 + name.length + data.length;
  }
  const size = central.reduce((s, p) => s + p.length, 0);
  const end = new DataView(new ArrayBuffer(22));
  end.setUint32(0, 0x06054b50, true); end.setUint16(8, files.length, true); end.setUint16(10, files.length, true);
  end.setUint32(12, size, true); end.setUint32(16, off, true);
  return new Blob([...parts, ...central, new Uint8Array(end.buffer)] as BlobPart[], { type: 'application/zip' });
}
