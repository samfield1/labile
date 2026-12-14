"""Selected SI blocks -> DFT TS references (xyz + refs.json) and competing pairs (pairs.json).

Selections and selectivity numbers are transcribed from each paper's main text (see notes).
Charge evidence:
  "explicit"  the SI/input states it (ORCA '*xyzfile 0 1', 'Charge = 0 Multiplicity = 1')
  "neutral-model"  no ions in the model, electron count consistent with the stated mechanism
                   (closed shell, or doublet for a radical cyclization). Flagged for Samuel.
"""
import json
import re
from pathlib import Path

import numpy as np

from labile.elements import covalent_radius
from labile.engines import tb
from labile.molecule import Molecule

ROOT = Path(__file__).resolve().parents[2] / "data" / "ts20"
Z = {e: i + 1 for i, e in enumerate(
    ["H", "He", "Li", "Be", "B", "C", "N", "O", "F", "Ne", "Na", "Mg", "Al", "Si", "P", "S", "Cl", "Ar", "K", "Ca", "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn", "Ga", "Ge", "As", "Se", "Br", "Kr", "Rb", "Sr", "Y", "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd", "In", "Sn", "Sb", "Te", "I"])}

# paper -> {name: block id}, charge, mult, evidence, level, notes
SEL = {
    "01-glauconic": dict(ts={"TS-8-E": 7, "TS-8-Z": 8, "TS-epi8-E": 10, "TS-epi8-Z": 12,
                             "TS-S15-8": 31, "TS-S15-epi8": 33},
                         charge=0, mult=1, ev="explicit (ORCA input '*xyzfile 0 1')",
                         level="wB97X-D3/def2-TZVP CPCM"),
    "02-daphnepapytone": dict(ts={"TSax": 11, "TSeq": 13}, charge=0, mult=1,
                              ev="neutral-model (NaBH4 + 3 MeOH, Tomoda model)",
                              level="SMD(MeOH)-B3LYP-D3/6-311++G(d,p) geometry"),
    "03-palhinine": dict(ts={"32a-TS": 1, "33a-TS": 2}, charge=-1, mult=1,
                         ev="derived: model has no Li, only BH(sBu)3-; neutral would be odd-electron",
                         level="B3LYP/6-31G** CPCM(THF) geometry"),
    "04-leptosphin": dict(ts={"TS1": 2, "TS2": 4}, charge=0, mult=1, ev="neutral-model",
                          level="see SI"),
    "05-aogacillin": dict(ts={"TS-I": 0, "TS-II": 1, "TS-III": 4, "TS-IV": 5}, charge=0, mult=1,
                          ev="neutral-model", level="see ESI"),
    "06-cyclolignans": dict(ts={"ts-I": 7, "ts-I-2": 9, "ts-I-anti": 10, "ts-I-anti-2": 8,
                                "ts-I-tBu": 11, "ts-I-tBu-2": 12, "ts-I-tBu-anti": 13,
                                "ts-I-tBu-anti-2": 14},
                            charge=0, mult=2, ev="neutral-model (radical cyclization, doublet)",
                            level="see SI"),
    "07-pgd2": dict(ts={"TS-1-syn-anti": 5, "TS-1-anti-anti": 6, "TS-2-anti-anti": 9,
                        "TS-2-syn-anti-anti": 10},
                    charge=0, mult=2, ev="neutral-model (radical 5-exo, doublet)",
                    level="B3LYP-D3/6-31+G* SMD(THF) geometry"),
    "08-pseudolaric": dict(ts={"TS-11-Exo1": 5, "TS-11-Exo2": 6, "TS-11-Exo3": 7, "TS-11-Exo4": 8,
                               "TS-11-Endo1": 9, "TS-11-Endo2": 10,
                               "TS-21-Exo1": 2, "TS-21-Exo2": 3, "TS-21-Endo": 4},
                           charge=0, mult=1, ev="explicit (SI 'Charge = 0 Multiplicity = 1')",
                           level="B3LYP-D3(BJ)/6-31G(d,p) CPCM geometry"),
    "13-collinoketones": dict(ts={"TS1": 6, "TS2": 7, "TS3": 8, "TS4": 9, "TS5": 10}, charge=0,
                              mult=1, ev="neutral-model", level="wB97X-D/def2-SVP geometry"),
    "14-spiroaspertrione": dict(ts={"TS-7-E8": 2}, charge=0, mult=1, ev="neutral-model",
                                level="see SM"),
    "15-lugdunomycin": dict(ts={f"TS{k}": 5 + k for k in range(1, 9)}, charge=0, mult=1,
                            ev="neutral-model", level="TZ2P/B3LYP-D3(BJ) geometry"),
    "16-acaulone": dict(ts={"TS-E-5": 7, "TS-E-6": 8, "TSregio-E-7": 9, "TSregio-E-8": 10,
                            "TS-Z-9": 12, "TS-Z-10": 13, "TSregio-Z-11": 14, "TSregio-Z-12": 15},
                        charge=0, mult=1, ev="neutral-model", level="see SI"),
}

# competing sets: major side first; ddG in kcal/mol (paper); side energy = min over conformers
PAIRS = [
    dict(paper="01-glauconic", step="9-ring enolate C-alkylation", major=["TS-8-E", "TS-8-Z"],
         minor=["TS-epi8-E", "TS-epi8-Z"], ddG=2.3, expt="epimer not observed",
         note="41.9 vs 51.5 kJ/mol"),
    dict(paper="02-daphnepapytone", step="NaBH4 axial vs equatorial", major=["TSax"], minor=["TSeq"],
         ddG=1.55, expt="epimer not observed", note="71.4 vs 77.9 kJ/mol"),
    dict(paper="03-palhinine", step="L-Selectride reduction", major=["32a-TS"], minor=["33a-TS"],
         ddG=13.2, expt="major only", note="15.7 vs 28.9 kcal/mol"),
    dict(paper="04-leptosphin", step="HPESW aldol", major=["TS1"], minor=["TS2"], ddG=6.36,
         expt="19:1"),
    dict(paper="05-aogacillin", step="dioxolanone aldol (19a)", major=["TS-I"], minor=["TS-II"],
         ddG=None, expt="19a favoured", note="sign only from main text"),
    dict(paper="05-aogacillin", step="dioxolanone aldol (19b)", major=["TS-III"], minor=["TS-IV"],
         ddG=None, expt="19b favoured", note="sign only from main text"),
    dict(paper="06-cyclolignans", step="radical cyclization 7a", major=["ts-I", "ts-I-2"],
         minor=["ts-I-anti", "ts-I-anti-2"], ddG=0.6, expt="2.6:1"),
    dict(paper="06-cyclolignans", step="radical cyclization 7q (tBu)", major=["ts-I-tBu", "ts-I-tBu-2"],
         minor=["ts-I-tBu-anti", "ts-I-tBu-anti-2"], ddG=1.4, expt=">20:1"),
    dict(paper="07-pgd2", step="5-exo radical cyclization (5a)", major=["TS-1-syn-anti"],
         minor=["TS-1-anti-anti"], ddG=1.5, expt=">=20:1"),
    dict(paper="07-pgd2", step="5-exo radical cyclization (5l, reversed)", major=["TS-2-anti-anti"],
         minor=["TS-2-syn-anti-anti"], ddG=1.5, expt="reversed selectivity"),
    dict(paper="08-pseudolaric", step="(4+3) exo vs endo (11')",
         major=["TS-11-Exo1", "TS-11-Exo2", "TS-11-Exo3", "TS-11-Exo4"],
         minor=["TS-11-Endo1", "TS-11-Endo2"], ddG=1.9, expt=">100:1 (matches dr)",
         note="11.0 vs 12.9 kcal/mol"),
    dict(paper="08-pseudolaric", step="(4+3) exo vs endo (21')", major=["TS-21-Exo1", "TS-21-Exo2"],
         minor=["TS-21-Endo"], ddG=1.1, expt="n/a", note="16.4 vs 17.5 kcal/mol"),
]


def g_from_context(ctx, key):
    m = re.findall(rf"{key}\s*=\s*(-?\d+\.\d+)", ctx)
    return float(m[-1]) if m else None


def main():
    refs, ok = {}, []
    outdir = ROOT / "refs"
    outdir.mkdir(parents=True, exist_ok=True)
    for paper, s in SEL.items():
        blocks = {b["id"]: b for b in json.loads((ROOT / "blocks" / f"{paper}.json").read_text())}
        for name, bid in s["ts"].items():
            b = blocks[bid]
            label = f"{paper}__{name}"
            xyz = f"{len(b['atoms'])}\n{label} from {b['source']} p{b['page']}\n" + "".join(
                f"{e} {x:.6f} {y:.6f} {z:.6f}\n" for e, x, y, z in b["atoms"])
            path = outdir / f"{label}.xyz"
            path.write_text(xyz)
            nel = sum(Z[a[0]] for a in b["atoms"]) - s["charge"]
            parity_ok = (nel % 2 == 0) == (s["mult"] % 2 == 1)
            m = Molecule.from_xyz(xyz, charge=s["charge"], mult=s["mult"], perceive=False)
            note, pairs = "", []
            try:
                r = tb.singlepoint(m, "GFN1-xTB")
                X = m.coords
                W = r.wbo
                n = m.n
                rc = [covalent_radius(int(z)) for z in m.numbers]
                D = np.linalg.norm(X[:, None] - X[None], axis=-1)
                rsum = np.add.outer(rc, rc)
                # a long bond with a high order (C-I at 2.6 A, WBO 0.8) is still breaking
                strong = ((W >= 0.75) & (D < 1.2 * rsum)) | (D < 1.15 * rsum)
                np.fill_diagonal(strong, False)
                alk = {3, 11, 19}
                for i in range(n):
                    for j in range(i + 1, n):
                        zi, zj = int(m.numbers[i]), int(m.numbers[j])
                        if strong[i, j] or zi in alk or zj in alk or (zi == 1 and zj == 1):
                            continue
                        rr = D[i, j] / (rc[i] + rc[j])
                        # 1.75 cap: benzene para C...C sits at rr 1.85 with WBO ~0.1
                        if not (1.15 <= rr <= 1.75) or W[i, j] < 0.08:
                            continue
                        # an H that is still fully bonded elsewhere is an H-bond, not a transfer
                        if (zi == 1 and strong[i].any()) or (zj == 1 and strong[j].any()):
                            continue
                        if 14 in (zi, zj) and D[i, j] > 2.5:  # hypervalent Si contacts
                            continue
                        # 1,3-related (share a bonded neighbour) is a contact, unless it is short
                        # enough to be a stretched 3-ring bond (an opening epoxide)
                        if rr > 1.4 and np.any(strong[i] & strong[j]):
                            continue
                        pairs.append([i, j, round(float(W[i, j]), 3), round(float(D[i, j]), 3)])
                # SN2 / SN1-like backside attack: the nucleophile sits ~180 deg from a breaking
                # bond (here >125 deg, 2.0-3.2 A, nearest wins) with almost no Wiberg order, so no order threshold finds it.
                for i, j, w, _ in list(pairs):
                    if w < 0.3 or D[i, j] / (rc[i] + rc[j]) > 1.45:
                        continue
                    for c, lg in ((i, j), (j, i)):
                        if m.numbers[c] != 6 or m.numbers[lg] in (1, 5, 6):  # LG: O, N, halide
                            continue
                        best = None
                        for k in range(n):
                            if k in (c, lg) or m.numbers[k] in (1, 3, 11, 19) or strong[c, k]:
                                continue
                            if not 2.0 < D[c, k] < 3.2 or np.any(strong[c] & strong[k]):
                                continue
                            u, v = X[k] - X[c], X[lg] - X[c]
                            ang = np.degrees(np.arccos(u @ v / np.linalg.norm(u) / np.linalg.norm(v)))
                            if ang > 125 and (best is None or D[c, k] < D[c, best]):
                                best = k
                        if best is not None and not any({best, c} == {p[0], p[1]} for p in pairs):
                            a, b2 = sorted((c, best))
                            pairs.append([a, b2, round(float(W[a, b2]), 3), round(float(D[a, b2]), 3)])
            except Exception as e:  # noqa: BLE001
                note = f"GFN1 failed: {e}"[:200]
            if name in s.get("pairs", {}):  # hand override, checked against the scheme
                pairs = [[i, j, round(float(W[i, j]), 3), round(float(D[i, j]), 3)]
                         for i, j in s["pairs"][name]]
            core = sorted({k for p in pairs for k in p[:2]})
            # reaction centre: pair atoms plus their heavy neighbours (bonded, d < 1.7 A)
            X = m.coords
            heavy = [k for k in range(m.n) if m.numbers[k] > 1]
            for k in list(core):
                core += [h for h in heavy if h not in core and np.linalg.norm(X[h] - X[k]) < 1.7]
            refs[label] = {"xyz": str(path), "charge": s["charge"], "mult": s["mult"],
                           "charge_evidence": s["ev"], "parity_ok": parity_ok, "level": s["level"],
                           "paper": paper, "name": name, "natoms": len(b["atoms"]),
                           "pairs": [p[:2] for p in pairs], "pairs_detail": pairs,
                           "core": sorted(set(core)), "step": paper, "note": note,
                           "G_si": g_from_context(b["context"], "Gtot") or g_from_context(b["context"], "G_HFIP")}
            ok.append(label)
            print(f"{label:42s} n={len(b['atoms']):3d} parity={'ok' if parity_ok else 'BAD'} "
                  f"pairs={[(p[0], p[1], p[2], p[3]) for p in pairs]} {note}", flush=True)
    (ROOT / "refs.json").write_text(json.dumps(refs, indent=1))
    pairs = [dict(p, major=[f"{p['paper']}__{x}" for x in p["major"]],
                  minor=[f"{p['paper']}__{x}" for x in p["minor"]]) for p in PAIRS]
    (ROOT / "pairs.json").write_text(json.dumps(pairs, indent=1))
    print(len(refs), "references,", len(pairs), "pairs")


if __name__ == "__main__":
    main()
