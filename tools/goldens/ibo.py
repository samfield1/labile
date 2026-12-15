"""IBO goldens: intrinsic bond orbitals, labels, bond/antibond orbitals, orthogonal Fock, E(2),
Lowdin shares, from labile.integrals (desktop reference) on tblite wavefunctions.

Writes tests/goldens/ibo/<case>_<method>.json. Each fixture stores the inputs (S from
integrals.overlap, tblite C/eps/occ) so the TS test is independent of overlap.ts.

c_occ = columns with occupation > 0.5, as live.py does. tb.py returns ONE set of spatial orbitals
even for open shells, with spin-summed occupations (the allyl SOMO has occupation 1.0), so the
selection includes the SOMO as if it were doubly occupied. Reproduced, not corrected.

    uv run python tools/goldens/ibo.py
"""
import json
import sys
import tempfile
from pathlib import Path

import numpy as np

from labile import basis

ROOT = Path(__file__).resolve().parents[2]
basis.CACHE_DIR = Path(tempfile.mkdtemp(prefix="labile-ibo-basis-"))  # never touch ~/.cache/labile
for lv in (1, 2):
    doc = json.loads((ROOT / "app" / "src" / "data" / f"gfn{lv}-basis.json").read_text())
    (basis.CACHE_DIR / f"gfn{lv}-basis.json").write_text(json.dumps(doc["shells"]))

sys.path.insert(0, str(Path(__file__).resolve().parent))
from cases import load  # noqa: E402

from labile import integrals  # noqa: E402
from labile.engines import tb  # noqa: E402
from labile.molecule import Molecule  # noqa: E402

OUT = ROOT / "tests" / "goldens" / "ibo"


def fl(a):
    return [float(v) for v in np.asarray(a, dtype=float).ravel()]


def bo_json(bos):
    return [{"kind": d["kind"], "ibo": d["ibo"], "atoms": d["atoms"], "pol": d["pol"], "x": fl(d["x"]),
             "xs": None if d["xs"] is None else fl(d["xs"])} for d in bos]


def e2_json(F, bos, pairs):
    out = []
    for dk, ak in pairs:
        d, a = bos[dk[0]], bos[ak[0]]
        xd = d["x"] if dk[1] == "x" else d["xs"]
        xa = a["x"] if ak[1] == "x" else a["xs"]
        r = integrals.e2(F, xd, xa)
        out.append({"donor": list(dk), "acceptor": list(ak), "xd": fl(xd), "xa": fl(xa),
                    "F_da": r["F_da"], "e_donor": r["e_donor"], "e_acceptor": r["e_acceptor"],
                    "E2": None if np.isnan(r["E2"]) else r["E2"]})
    return out


def build(name, mol, method, atom_sets):
    with basis.using(method):
        r = tb.singlepoint(mol, method)
        nums, xyz = mol.numbers, mol.coords
        S = integrals.overlap(nums, xyz)
        sh, smh, aoatom = integrals.orth_basis(nums, xyz)
        occ = r.occupations > 0.5
        c_occ = r.coefficients[:, occ]
        C, q = integrals.ibos(nums, xyz, c_occ)
        syms = mol.symbols
        labels = [integrals.ibo_label(q[k], syms) for k in range(q.shape[0])]
        F = integrals.fock_orth(sh, r.coefficients, r.orbital_energies)
        bos = {}
        for key, atoms in atom_sets.items():
            bos[key] = {"atoms": atoms,
                        "orbitals": bo_json(integrals.bond_orbitals(nums, xyz, C, q, atoms, s_half=sh, aoatom=aoatom))}
        homo = int(np.nonzero(occ)[0].max())
        lowdin = {str(k): fl(integrals.lowdin_shares(nums, xyz, r.coefficients[:, k])) for k in (homo, homo + 1)}
    return {"name": name, "method": method, "numbers": [int(z) for z in nums], "symbols": list(syms),
            "n": int(S.shape[0]), "nocc": int(occ.sum()), "S": fl(S), "C_mo": fl(r.coefficients),
            "eps": fl(r.orbital_energies), "occ": fl(r.occupations), "c_occ_cols": np.nonzero(occ)[0].tolist(),
            "sHalf": fl(sh), "sMhalf": fl(smh), "aoatom": [int(v) for v in aoatom],
            "ibo_C": fl(C), "ibo_q": fl(q), "labels": labels, "F": fl(F), "bond_orbitals": bos,
            "lowdin": lowdin, "_F": F}


def put(doc, bo_pairs):
    F = doc.pop("_F")
    for key, pairs in bo_pairs.items():
        bos = doc["bond_orbitals"][key]["orbitals"]
        # rebuild numpy views for e2
        for d in bos:
            d["x"] = np.array(d["x"]); d["xs"] = None if d["xs"] is None else np.array(d["xs"])
        doc["bond_orbitals"][key]["e2"] = e2_json(F, bos, pairs)
        for d in bos:
            d["x"] = fl(d["x"]); d["xs"] = None if d["xs"] is None else fl(d["xs"])
    p = OUT / f"{doc['name']}_{doc['method'].split('-')[0].lower()}.json"
    p.write_text(json.dumps(doc, separators=(",", ":")))
    print(p.name, f"{p.stat().st_size / 1e6:.2f} MB", "nocc", doc["nocc"], doc["labels"])


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    cases = {k: Molecule.from_json(v) for k, v in load().items()}
    for name, method in [("formamide", "GFN2-xTB"), ("formamide", "GFN1-xTB"), ("butadiene", "GFN2-xTB"),
                         ("allyl", "GFN2-xTB"), ("da_endo_ts", "GFN2-xTB"), ("michael_ts", "GFN2-xTB")]:
        mol = cases[name]
        syms = mol.symbols
        if name == "formamide":  # N0 C1 O2
            sets = {"CO": [1, 2], "CN": [0, 1], "O": [2]}
        elif name == "butadiene":  # C0..C3
            sets = {"C0C1": [0, 1], "C1C2": [1, 2]}
        elif name == "allyl":
            sets = {"C0C1": [0, 1], "C1C2": [1, 2]}
        elif name == "michael_ts":  # timing case; one atom set only
            sets = {"C0": [0]}
        else:  # da_endo_ts: bonds (6,7) and (5,10) are the forming partial bonds (order 0.5)
            sets = {"partial67": [6, 7], "partial5_10": [5, 10], "CO": [0, 1], "CC89": [8, 9], "C8": [8]}
        doc = build(name, mol, method, sets)
        # e2 pairs: (key-independent): indices into the bond-orbital list of each atom set
        pairs = {}
        for key, v in doc["bond_orbitals"].items():
            bos = v["orbitals"]
            ps = []
            for a in range(len(bos)):
                for b in range(len(bos)):
                    if a == b and bos[a]["xs"] is None:
                        continue
                    if bos[a]["xs"] is None and False:
                        continue
                    # donor = bond/lone pair x, acceptor = antibond xs of orbital b
                    if bos[b]["xs"] is not None:
                        ps.append(((a, "x"), (b, "xs")))
            pairs[key] = ps[:8]
        # build e2 with bo dicts being numpy again: put() handles conversion
        put(doc, pairs)


if __name__ == "__main__":
    main()
