"""Overlap goldens: S and cross-geometry S from the PySCF reference (labile.integrals), tblite AO order.

Writes tests/goldens/overlap/{same_gfn1,same_gfn2,cross,dshell}.json.
  same_gfn<k>: S for every case in cases.json at GFN<k>.
  cross: <AO(R)|AO(R')> for butadiene, da_endo_ts, allyl, with R' = R + 0.05 A fixed-seed random
         displacement ("small") and R' = R + shift of 0.5 A along (1,2,3)/sqrt(14) ("shift"), GFN2.
  dshell: molecules with d shells (coordinates stored here: not in cases.json), both levels.
Matrices are flat row-major, rounded to 1e-13 (the test tolerance is 1e-10).

    uv run python tools/goldens/overlap.py
"""
import json
import sys
import tempfile
from pathlib import Path

import numpy as np

from labile import basis

# never touch ~/.cache/labile (the live server uses it): seed a private cache from the static
# JSON (same raw xtb [GTO] data basis.py would fetch), so no xtb call is needed
ROOT = Path(__file__).resolve().parents[2]
basis.CACHE_DIR = Path(tempfile.mkdtemp(prefix="labile-overlap-basis-"))
for lv in (1, 2):
    doc = json.loads((ROOT / "app" / "src" / "data" / f"gfn{lv}-basis.json").read_text())
    (basis.CACHE_DIR / f"gfn{lv}-basis.json").write_text(json.dumps(doc["shells"]))

sys.path.insert(0, str(Path(__file__).resolve().parent))
from cases import load  # noqa: E402

from labile import integrals  # noqa: E402
from labile.molecule import Molecule, from_smiles  # noqa: E402

OUT = ROOT / "tests" / "goldens" / "overlap"
METHOD = {1: "GFN1-xTB", 2: "GFN2-xTB"}


def flat(S):
    return [round(float(v), 13) for v in np.asarray(S).ravel()]


def correct_perm(numbers):
    """Index map idx with C_pyscf[idx[k]] = C_tblite[k], for the REAL PySCF AO order.

    PySCF sorts the shells of an atom by angular momentum (s, p, d), whereas tblite/xtb keep the
    Molden order, which for transition metals (Sc-Cu, Y-Ag, La-Au) is d, s, p (verified: tblite
    orbital coefficients satisfy C^T S C = 1 to 1e-10 only in this order). The reference
    integrals.tblite_to_pyscf_perm assumes PySCF keeps the shell order, so integrals.overlap /
    cross_overlap return a scrambled matrix for those elements (identical for all others). This
    generator uses the correct map; the TS matches it. Bug reported to the lead.
    """
    idx, pos = [], 0
    for z in numbers:
        ls = [sh.l for sh in basis.shells_for(int(z))]
        off, p = {}, pos
        for k in sorted(range(len(ls)), key=lambda k: ls[k]):  # PySCF shell order (stable)
            off[k] = p
            p += 2 * ls[k] + 1
        for k, l in enumerate(ls):
            o = off[k]
            idx += [o + 1, o + 2, o] if l == 1 else list(range(o, o + 2 * l + 1))
        pos = p
    return np.array(idx)


def S_of(numbers, coords, level):
    with basis.using(METHOD[level]):
        m = integrals.pyscf_mol(numbers, coords)
        Sp = m.intor("int1e_ovlp")
        idx = correct_perm(numbers)
        S = Sp[np.ix_(idx, idx)]
        sorted_all = all(
            [sh.l for sh in basis.shells_for(int(z))] == sorted(sh.l for sh in basis.shells_for(int(z))) for z in numbers)
        if sorted_all:  # the reference is right here: must agree exactly
            assert abs(S - integrals.overlap(numbers, coords)).max() < 1e-13
        return S


def put(name, doc):
    p = OUT / name
    p.write_text(json.dumps(doc, separators=(",", ":")))
    print(f"{name}: {p.stat().st_size / 1e6:.2f} MB")


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    cases = {k: Molecule.from_json(v) for k, v in load().items()}

    for lv in (1, 2):
        doc = {"method": METHOD[lv], "level": lv, "cases": {}}
        for k, m in cases.items():
            S = S_of(m.numbers, m.coords, lv)
            doc["cases"][k] = {"numbers": [int(z) for z in m.numbers], "coords": m.coords.tolist(), "n": S.shape[0], "S": flat(S)}
        put(f"same_gfn{lv}.json", doc)

    rng = np.random.default_rng(20261214)
    cross = {"method": METHOD[2], "level": 2, "cases": {}}
    for k in ("butadiene", "da_endo_ts", "allyl"):
        m = cases[k]
        a = m.coords
        for tag, b in (("small", a + rng.uniform(-0.05, 0.05, a.shape)),
                       ("shift", a + 0.5 * np.array([1.0, 2.0, 3.0]) / np.sqrt(14.0))):
            with basis.using(METHOD[2]):
                S = integrals.cross_overlap(m.numbers, a, b)  # all cases here are H/C/N/O: reference is right
            cross["cases"][f"{k}_{tag}"] = {"numbers": [int(z) for z in m.numbers], "coordsA": a.tolist(), "coordsB": b.tolist(),
                                            "n": S.shape[0], "S": flat(S)}
    put("cross.json", cross)

    # d-shell molecules. Hand-built FeCl4(2-) (tetrahedral) and a Ti/O/Cl cluster have no SMILES embed.
    mols = {}
    for name, smi in (("mesylate", "CS(=O)(=O)[O-]"), ("chloroform", "ClC(Cl)Cl"), ("pcl3", "P(Cl)(Cl)Cl")):
        mols[name] = from_smiles(smi)
    t = 2.25 / np.sqrt(3.0)
    fe = np.array([[0, 0, 0], [t, t, t], [t, -t, -t], [-t, t, -t], [-t, -t, t], [0.3, 0.2, 3.4], [-0.5, 0.1, 4.1], [0.9, 0.4, 3.9]])
    mols["fecl4_h2o"] = Molecule(np.array([26, 17, 17, 17, 17, 8, 1, 1]), fe, {}, -2, 1, "fecl4_h2o")
    ti = np.array([[0, 0, 0], [1.9, 0.1, 0.2], [-0.9, 1.8, -0.3], [-1.0, -1.7, 0.4], [0.2, 0.3, 2.0], [0.4, -0.2, -2.1]], float)
    mols["ticl3o"] = Molecule(np.array([22, 17, 17, 17, 8, 8]), ti, {}, 0, 1, "ticl3o2")
    dd = {"cases": {}}
    for k, m in mols.items():
        entry = {"numbers": [int(z) for z in m.numbers], "coords": np.asarray(m.coords).tolist()}
        for lv in (1, 2):
            try:
                S = S_of(m.numbers, m.coords, lv)
            except Exception as e:  # noqa: BLE001
                print(f"{k} GFN{lv}: skipped ({e})")
                continue
            entry[f"S{lv}"] = flat(S)
            entry["n"] = S.shape[0]
        dd["cases"][k] = entry
    put("dshell.json", dd)
    for lv in (1, 2):
        with basis.using(METHOD[lv]):
            print(lv, "d shells:", {k: sum(1 for z in m.numbers for sh in basis.shells_for(int(z)) if sh.l == 2) for k, m in mols.items()})
    # normalisation diagnostics
    m = cases["da_endo_ts"]
    S = S_of(m.numbers, m.coords, 2)
    print("diag range da_endo_ts GFN2:", np.diag(S).min(), np.diag(S).max())


main()
