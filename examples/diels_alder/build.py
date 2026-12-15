"""Build labile's default example: furan + maleic anhydride, endo vs exo.

The textbook case of kinetic vs thermodynamic control: the endo adduct forms faster, the exo
adduct is the more stable one. Furan rather than cyclopentadiene because Cp + MA is so
exothermic that at this level both restrained TSs score below the reactant complex. Five structures: the reactant complex, the endo and exo TSs and
the two adducts. Every structure goes through the app's own path (server._run_job: 'ffmin' then
'gfnts'), so stored energies carry the app's method label. Each TS is built from its own adduct
(the two new C-C bonds become 0.5, the diene and dienophile bonds 1.5); the reactant complex is
the endo TS with both forming bonds removed, relaxed to its nearest minimum. Everything is
superimposed on the endo TS so flipping snapshots only moves atoms that move.

Run:  uv run python examples/diels_alder/build.py
Out:  src/labile/web/examples/diels_alder.json (listed in examples/index.json; keeps its "meta" block)
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Chem.EnumerateStereoisomers import EnumerateStereoisomers

from labile import server
from labile.molecule import Molecule, from_smiles

OUT = Path(__file__).resolve().parents[2] / "src" / "labile" / "web" / "examples" / "diels_alder.json"
META = {
    "rxn": "Diels–Alder: furan + maleic anhydride, endo (kinetic) vs exo (thermodynamic)",
    "title": "Rulíšek, L. et al. An Experimental and Theoretical Study of Stereoselectivity of Furan–Maleic Anhydride and Furan–Maleimide Diels–Alder Reactions",
    "journal": "J. Org. Chem.", "year": 2005, "doi": "10.1021/jo050759z",
    "note": "GFN2//GFN1 restrained puts the endo TS 0.4 kcal/mol below exo and the exo adduct 0.8 below endo, the experimental pattern. The +3 kcal/mol barrier over the reactant complex is far too low; trust the gaps, not the barrier.",
}
# The adduct, 7-oxanorbornene-2,3-dicarboxylic anhydride; stereo is enumerated below.
ADDUCT = "O=C1OC(=O)C2C1C1C=CC2O1"
SEEDS = (11, 23, 37)
KCAL = 627.509474


def run(op: str, mol: Molecule) -> dict:
    msg = {"molecule": mol.to_json(), "method": "GFN2-xTB", "solvent": None, "restraints": [], "params": {}}
    return server._run_job(op, msg, lambda _d: None)


def relax(mol: Molecule) -> tuple[Molecule, dict]:
    """Minimize then GFN TS, exactly the app's two buttons."""
    m = Molecule.from_json(run("ffmin", mol)["molecule"])
    res = run("gfnts", m)
    return Molecule.from_json(res["molecule"]), res


def frame(rd: Chem.Mol) -> dict[str, int]:
    """Norbornene atom roles: c1/c4 bridgeheads, c2/c3 anhydride carbons, c5=c6 alkene, c7 the
    one-atom bridge (CH2 from cyclopentadiene, O from furan: the ring O not in the anhydride)."""
    c7 = next(a.GetIdx() for a in rd.GetAtoms() if a.IsInRing() and (
        (a.GetSymbol() == "C" and a.GetTotalNumHs(includeNeighbors=True) == 2) or
        (a.GetSymbol() == "O" and all(n.GetSymbol() == "C" and n.GetTotalNumHs(includeNeighbors=True) == 1
                                      for n in a.GetNeighbors()))))
    c1, c4 = (n.GetIdx() for n in rd.GetAtomWithIdx(c7).GetNeighbors() if n.GetSymbol() == "C")
    def alkene(b):
        return next(n.GetIdx() for n in rd.GetAtomWithIdx(b).GetNeighbors()
                    if rd.GetBondBetweenAtoms(b, n.GetIdx()).GetBondType() == Chem.BondType.SINGLE
                    and n.GetSymbol() == "C" and any(bb.GetBondType() == Chem.BondType.DOUBLE and
                    bb.GetOtherAtom(n).GetSymbol() == "C" for bb in n.GetBonds()))
    c6, c5 = alkene(c1), alkene(c4)
    def sp3(b, skip):
        return next(n.GetIdx() for n in rd.GetAtomWithIdx(b).GetNeighbors()
                    if n.GetSymbol() == "C" and n.GetIdx() not in skip)
    c2, c3 = sp3(c1, {c6, c7}), sp3(c4, {c5, c7})
    return {"c1": c1, "c2": c2, "c3": c3, "c4": c4, "c5": c5, "c6": c6, "c7": c7}


def adducts() -> dict[str, str]:
    """The two cis-fused adducts, labelled endo/exo from 3D: endo puts the anhydride under the
    C5=C6 bridge, exo under the CH2 bridge. Stereo enumeration also yields trans-fused isomers that
    embed only under strain (MMFF ~40 kcal/mol above), so each class keeps its lowest-MMFF member."""
    best: dict[str, tuple[float, str]] = {}
    for iso in EnumerateStereoisomers(Chem.MolFromSmiles(ADDUCT)):
        smi = Chem.MolToSmiles(iso)
        m = Chem.AddHs(iso)
        if AllChem.EmbedMolecule(m, randomSeed=7) != 0:
            continue
        AllChem.MMFFOptimizeMolecule(m, maxIters=2000)
        e = AllChem.MMFFGetMoleculeForceField(m, AllChem.MMFFGetMoleculeProperties(m)).CalcEnergy()
        x = m.GetConformer().GetPositions()
        f = frame(m)
        ring = set(f.values())
        co = [n.GetIdx() for c in ("c2", "c3") for n in m.GetAtomWithIdx(f[c]).GetNeighbors()
              if n.GetAtomicNum() == 6 and n.GetIdx() not in ring]
        base = x[[f["c2"], f["c3"]]].mean(0)
        anh = x[co].mean(0) - base        # which face the anhydride carbonyls sit on
        alk = x[[f["c5"], f["c6"]]].mean(0) - base
        kind = "endo" if anh @ alk > anh @ (x[f["c7"]] - base) else "exo"
        if kind not in best or e < best[kind][0]:
            best[kind] = (e, smi)
    assert set(best) == {"endo", "exo"}, best
    return {k: v[1] for k, v in best.items()}


def best_conformer(smiles: str) -> tuple[Molecule, dict]:
    out = [relax(from_smiles(smiles, seed=s)) for s in SEEDS]
    return min(out, key=lambda t: t[1]["energy_hartree"])


def key(i: int, j: int) -> tuple[int, int]:
    return (min(i, j), max(i, j))


def ts_from_adduct(prod: Molecule, smiles: str) -> Molecule:
    f = frame(Chem.AddHs(Chem.MolFromSmiles(smiles)))
    m = prod.copy()
    b = m.bonds
    b[key(f["c1"], f["c2"])] = 0.5   # forming
    b[key(f["c3"], f["c4"])] = 0.5   # forming
    b[key(f["c2"], f["c3"])] = 1.5   # dienophile C=C
    b[key(f["c1"], f["c6"])] = 1.5   # diene termini
    b[key(f["c4"], f["c5"])] = 1.5
    b[key(f["c5"], f["c6"])] = 1.5   # diene centre
    m.title = ""
    return m


def reactants_from_ts(ts: Molecule, smiles: str) -> Molecule:
    f = frame(Chem.AddHs(Chem.MolFromSmiles(smiles)))
    m = ts.copy()
    b = m.bonds
    b.pop(key(f["c1"], f["c2"]))
    b.pop(key(f["c3"], f["c4"]))
    b[key(f["c2"], f["c3"])] = 2.0
    b[key(f["c1"], f["c6"])] = 2.0
    b[key(f["c4"], f["c5"])] = 2.0
    b[key(f["c5"], f["c6"])] = 1.0
    return m


def align(mol: Molecule, ref: Molecule) -> Molecule:
    """Kabsch onto ref over all heavy atoms (same atom order: every structure comes from one adduct
    numbering)."""
    h = mol.numbers > 1
    P, Q = mol.coords[h], ref.coords[h]
    pc, qc = P.mean(0), Q.mean(0)
    u, _, vt = np.linalg.svd((P - pc).T @ (Q - qc))
    R = u @ np.diag([1, 1, np.sign(np.linalg.det(u @ vt))]) @ vt
    out = mol.copy()
    out.coords = (mol.coords - pc) @ R + qc
    return out


def main() -> None:
    smi = adducts()
    prods = {k: best_conformer(s) for k, s in smi.items()}
    tss = {k: relax(ts_from_adduct(prods[k][0], smi[k])) for k in ("endo", "exo")}
    # exo atoms renumbered? No: both adducts come from SMILES with the same canonical atom order,
    # checked below, so one numbering serves all five structures.
    assert [a.GetSymbol() for a in Chem.AddHs(Chem.MolFromSmiles(smi["endo"])).GetAtoms()] == \
           [a.GetSymbol() for a in Chem.AddHs(Chem.MolFromSmiles(smi["exo"])).GetAtoms()]
    react = relax(reactants_from_ts(tss["endo"][0], smi["endo"]))

    rows = [("reactants (complex)", react, "sm"), ("endo TS", tss["endo"], "ts_endo"), ("exo TS", tss["exo"], "ts_exo"),
            ("endo adduct", prods["endo"], "p_endo"), ("exo adduct", prods["exo"], "p_exo")]
    ref = tss["endo"][0]
    x = ref.coords - ref.coords.mean(0)
    ref = ref.copy()
    ref.coords = x @ np.linalg.svd(x, full_matrices=False)[2].T
    entries = []
    for name, (mol, res), role in rows:
        m = align(mol, ref)
        m.title = name
        entries.append({"name": name, "role": role, "molecule": m.to_json(), "energy": res["energy_hartree"],
                        "method": res["method"], "solvent": None})
    e0 = entries[0]["energy"]
    for e in entries:
        print(f"  {e['name']:20s} {KCAL * (e['energy'] - e0):+7.1f} kcal/mol  [{e['method']}]")
    # Reference row is the reactant complex (first entry).
    OUT.write_text(json.dumps({"title": "Furan + maleic anhydride: endo (kinetic) vs exo (thermodynamic)",
                               "show": "sm", "meta": META, "entries": entries}, indent=1))
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
