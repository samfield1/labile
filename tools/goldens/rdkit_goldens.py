"""Goldens for the custom RDKit wasm build (app/src/engine/rdkit.ts), from Python RDKit 2026.09.3.

Writes tests/goldens/rdkit/{ff,embed,addhs,bonds,parse,molblock}.json. Each case dumps the exact
"RMol" input that the wasm binding is given (atoms, formal charges, bond types, coords) next to
what the Python reference returned, so the vitest side replays nothing but the binding call.

Run: `uv run python tools/goldens/rdkit_goldens.py`  (needs the desktop `labile` package and rdkit).

The ff cases do not re-implement tsff.minimize: they run it unchanged and intercept two things,
Chem.SanitizeMol (to dump the graph as _rdkit_graph builds it, before sanitisation) and the
force-field constructors (to record the constraints tsff adds). The recorded constraints are then
replayed in plain Python on the dumped graph and must reproduce tsff.minimize's coordinates.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

# This file is named rdkit.py (as the module list asks), so the script directory must not shadow the
# real package while it is imported.
_HERE = Path(__file__).resolve().parent
sys.path[:] = [p for p in sys.path if Path(p or ".").resolve() != _HERE]
from rdkit import Chem  # noqa: E402
from rdkit.Chem import AllChem, rdDetermineBonds, rdForceFieldHelpers  # noqa: E402

sys.path.append(str(_HERE))
import cases  # noqa: E402

from labile import tsff  # noqa: E402
from labile.molecule import Molecule, from_smiles  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "tests" / "goldens" / "rdkit"
SEED = 0xC0FFEE


def rmol(m: Chem.Mol, conf_id: int | None = -1, coords: bool = True) -> dict:
    """RMol JSON of an RDKit mol (the conventions of labile_ext.cpp putRMol)."""
    atoms = []
    for a in m.GetAtoms():
        d = {"z": a.GetAtomicNum()}
        if a.GetFormalCharge():
            d["chg"] = a.GetFormalCharge()
        if a.GetNumRadicalElectrons():
            d["rad"] = a.GetNumRadicalElectrons()
        if a.GetIsotope():
            d["iso"] = a.GetIsotope()
        if a.GetNoImplicit():
            d["noImplicit"] = True
        if a.GetNumExplicitHs():
            d["nH"] = a.GetNumExplicitHs()
        if a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED:
            d["chi"] = int(a.GetChiralTag())
        atoms.append(d)
    bonds = []
    for b in m.GetBonds():
        d = {"i": b.GetBeginAtomIdx(), "j": b.GetEndAtomIdx(), "type": float(b.GetBondTypeAsDouble())}
        sa = list(b.GetStereoAtoms())
        if b.GetStereo() != Chem.BondStereo.STEREONONE and len(sa) == 2:
            d["st"] = int(b.GetStereo())
            d["sa"] = sa
        bonds.append(d)
    out = {"atoms": atoms, "bonds": bonds}
    if coords and m.GetNumConformers():
        c = m.GetConformer(conf_id)
        out["coords"] = [list(map(float, c.GetAtomPosition(i))) for i in range(m.GetNumAtoms())]
    return out


def mol_from_json(d: dict) -> Molecule:
    return Molecule.from_json(d)


# -- ff -------------------------------------------------------------------------------------------


class _FFProxy:
    """Delegates to a PyForceField and records the constraint calls tsff makes."""

    def __init__(self, ff, kind, log):
        self._ff, self._kind, self._log = ff, kind, log

    def __getattr__(self, name):
        attr = getattr(self._ff, name)
        if name.endswith("AddDistanceConstraint"):
            def f(i, j, relative, lo, hi, k):
                self._log.append({"kind": "distance", "i": int(i), "j": int(j), "relative": bool(relative),
                                  "min": float(lo), "max": float(hi), "k": float(k)})
                return attr(i, j, relative, lo, hi, k)
            return f
        if name.endswith("AddAngleConstraint"):
            def g(i, j, kk, relative, lo, hi, k):
                self._log.append({"kind": "angle", "i": int(i), "j": int(j), "k_atom": int(kk),
                                  "relative": bool(relative), "min": float(lo), "max": float(hi), "k": float(k)})
                return attr(i, j, kk, relative, lo, hi, k)
            return g
        return attr


def ff_case(name: str) -> dict:
    mol = mol_from_json(cases.load()[name])
    captured: dict = {"constraints": [], "graph": None}

    real_sanitize = Chem.SanitizeMol
    real_mmff = rdForceFieldHelpers.MMFFGetMoleculeForceField
    real_uff = AllChem.UFFGetMoleculeForceField

    def sanitize(m, *a, **k):
        if captured["graph"] is None:
            captured["graph"] = rmol(m, coords=False)
        return real_sanitize(m, *a, **k)

    Chem.SanitizeMol = sanitize
    rdForceFieldHelpers.MMFFGetMoleculeForceField = lambda *a, **k: _FFProxy(real_mmff(*a, **k), "MMFF94", captured["constraints"])
    AllChem.UFFGetMoleculeForceField = lambda *a, **k: _FFProxy(real_uff(*a, **k), "UFF", captured["constraints"])
    try:
        x, info = tsff.minimize(mol, mol.coords)
    finally:
        Chem.SanitizeMol = real_sanitize
        rdForceFieldHelpers.MMFFGetMoleculeForceField = real_mmff
        AllChem.UFFGetMoleculeForceField = real_uff

    # the graph tsff._graph sees also has the final UpdatePropertyCache; same atoms and bonds
    graph = captured["graph"]
    graph["coords"] = [list(map(float, c)) for c in mol.coords]
    return {
        "name": name,
        "rmol": graph,
        "opts": {"sanitize": "partial", "forcefield": "auto", "ignoreInterfragInteractions": False,
                 "maxIters": 2000, "constraints": captured["constraints"]},
        "expected": {"coords": x.tolist(), "ff": info["ff"], "converged": info["ff_converged"],
                     "energy": info["ff_energy"]},
    }


# -- embed ----------------------------------------------------------------------------------------


def embed_case(smiles: str, n_confs: int = 10, max_iters: int = 500) -> dict:
    """labile.molecule.from_smiles, step by step, keeping every conformer."""
    rd = Chem.MolFromSmiles(smiles)
    graph = rmol(rd, coords=False)
    rdh = Chem.AddHs(rd)
    ps = AllChem.ETKDGv3()
    ps.randomSeed = SEED
    ids = list(AllChem.EmbedMultipleConfs(rdh, numConfs=n_confs, params=ps))
    res = AllChem.MMFFOptimizeMoleculeConfs(rdh, maxIters=max_iters)
    confs = []
    for cid, (flag, e) in zip(ids, res):
        confs.append({"id": cid, "status": int(flag), "energy": float(e),
                      "coords": [list(map(float, rdh.GetConformer(cid).GetAtomPosition(i))) for i in range(rdh.GetNumAtoms())]})
    ok = [(c["energy"], c["id"]) for c in confs if c["status"] == 0]
    best = min(ok)[1] if ok else ids[0]
    ref = from_smiles(smiles)  # the full Python path (also checks our replay is faithful)
    bc = next(c for c in confs if c["id"] == best)
    assert np.allclose(np.array(bc["coords"]), ref.coords, atol=1e-9) or "." in smiles
    return {"smiles": smiles, "numConfs": n_confs, "maxIters": max_iters, "seed": SEED,
            "rmol_noHs": graph, "numAtoms": rdh.GetNumAtoms(), "confs": confs, "best": best,
            "formalCharge": Chem.GetFormalCharge(rdh),
            "bonds_hs": [[b.GetBeginAtomIdx(), b.GetEndAtomIdx(), float(b.GetBondTypeAsDouble())] for b in rdh.GetBonds()]}


def embed_single_case(smiles: str, dummy: bool) -> dict:
    """server.py /api/fragment (dummy -> D) or molecule.loads' single EmbedMolecule path."""
    rd = Chem.MolFromSmiles(smiles)
    graph = rmol(rd, coords=False)
    rdh = Chem.AddHs(rd)
    if dummy:
        for a in rdh.GetAtoms():
            if a.GetAtomicNum() == 0:
                a.SetAtomicNum(1)
                a.SetIsotope(2)
    AllChem.EmbedMolecule(rdh, randomSeed=SEED)
    flag = AllChem.MMFFOptimizeMolecule(rdh)  # python default maxIters 200
    props = rdForceFieldHelpers.MMFFGetMoleculeProperties(rdh)
    ff = rdForceFieldHelpers.MMFFGetMoleculeForceField(rdh, props)
    return {"smiles": smiles, "dummy": dummy, "rmol_noHs": graph, "numAtoms": rdh.GetNumAtoms(),
            "status": int(flag), "energy": float(ff.CalcEnergy()),
            "coords": [list(map(float, rdh.GetConformer().GetAtomPosition(i))) for i in range(rdh.GetNumAtoms())],
            "zs": [a.GetAtomicNum() for a in rdh.GetAtoms()], "isos": [a.GetIsotope() for a in rdh.GetAtoms()]}


# -- add_hs ---------------------------------------------------------------------------------------


def addhs_case(name: str, numbers, coords, bonds) -> dict:
    m = Molecule(np.array(numbers), np.array(coords), bonds, 0, 1, name)
    rd = m.to_rdkit()
    for a in rd.GetAtoms():
        a.SetNoImplicit(False)
    inp = rmol(rd)  # what add_hydrogens hands to AddHs after clearing NoImplicit
    # python reference: Molecule.add_hydrogens
    new = m.add_hydrogens()
    return {"name": name, "rmol": inp, "n_heavy": m.n,
            "expected": {"numbers": new.numbers.tolist(), "coords": new.coords.tolist(),
                         "hbonds": [[i, j] for (i, j) in new.bonds if j >= m.n or i >= m.n]}}


# -- bonds ----------------------------------------------------------------------------------------


def bonds_case(name: str, charge: int) -> dict:
    mol = mol_from_json(cases.load()[name])
    rw = Chem.RWMol()
    for z in mol.numbers:
        rw.AddAtom(Chem.Atom(int(z)))
    conf = Chem.Conformer(mol.n)
    for k, c in enumerate(mol.coords):
        conf.SetAtomPosition(k, c.tolist())
    rw.AddConformer(conf)
    m = rw.GetMol()
    rdDetermineBonds.DetermineBonds(m, charge=charge)
    return {"name": name, "charge": charge, "numbers": mol.numbers.tolist(), "coords": mol.coords.tolist(),
            "bonds": [{"i": b.GetBeginAtomIdx(), "j": b.GetEndAtomIdx(), "type": float(b.GetBondTypeAsDouble())}
                      for b in m.GetBonds()]}


# -- parse / molblock -----------------------------------------------------------------------------


def parse_smiles_case(smiles: str, kekulize: bool = False) -> dict:
    m = Chem.MolFromSmiles(smiles)
    if kekulize:
        Chem.Kekulize(m, clearAromaticFlags=False)
    return {"fmt": "smiles", "text": smiles, "opts": {"kekulize": kekulize}, "rmol": rmol(m, coords=False),
            "formalCharge": Chem.GetFormalCharge(m),
            "numRadicals": sum(a.GetNumRadicalElectrons() for a in m.GetAtoms()), "has3D": False,
            "smiles": Chem.MolToSmiles(m)}


def parse_molblock_case(smiles: str) -> dict:
    """A 3D mol block as a user would load it (written by RDKit from an embedded molecule)."""
    mol = from_smiles(smiles)
    rdh = Chem.AddHs(Chem.MolFromSmiles(smiles))
    AllChem.EmbedMolecule(rdh, randomSeed=SEED)
    block = Chem.MolToMolBlock(rdh)
    m = Chem.MolFromMolBlock(block, removeHs=False, sanitize=True)
    Chem.Kekulize(m, clearAromaticFlags=False)
    return {"fmt": "molblock", "text": block, "smilesOfBlock": smiles, "opts": {"kekulize": True}, "rmol": rmol(m),
            "formalCharge": Chem.GetFormalCharge(m),
            "numRadicals": sum(a.GetNumRadicalElectrons() for a in m.GetAtoms()),
            "has3D": bool(m.GetConformer().Is3D()), "smiles": Chem.MolToSmiles(m)}


def parse_cdxml_case(path: Path) -> dict:
    text = path.read_text()
    mols = [m for m in Chem.MolsFromCDXML(text, sanitize=True, removeHs=False) if m]
    combo = mols[0]
    for m in mols[1:]:
        combo = Chem.CombineMols(combo, m)
    return {"fmt": "cdxml", "file": path.name, "text": text, "nFragments": len(mols),
            "fragmentAtoms": [m.GetNumAtoms() for m in mols], "smiles": Chem.MolToSmiles(combo),
            "combinedAtoms": combo.GetNumAtoms()}


def molblock_case(name: str) -> dict:
    mol = mol_from_json(cases.load()[name])
    rd = mol.to_rdkit()
    return {"name": name, "rmol": rmol(rd), "expected": Chem.MolToMolBlock(rd)}


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    cs = cases.load()

    ffs = [ff_case("da_endo_ts"), ff_case("michael_ts"), ff_case("allyl")]
    def replay(c, mm):
        rd = Chem.RWMol()
        for a in c["rmol"]["atoms"]:
            at = Chem.Atom(a["z"])
            at.SetFormalCharge(a.get("chg", 0))
            at.SetNoImplicit(a.get("noImplicit", False))
            rd.AddAtom(at)
        bt = {1.0: Chem.BondType.SINGLE, 1.5: Chem.BondType.AROMATIC, 2.0: Chem.BondType.DOUBLE, 3.0: Chem.BondType.TRIPLE}
        for b in c["rmol"]["bonds"]:
            rd.AddBond(b["i"], b["j"], bt[b["type"]])
        m = rd.GetMol()
        try:
            Chem.SanitizeMol(m, Chem.SanitizeFlags.SANITIZE_ALL ^ Chem.SanitizeFlags.SANITIZE_PROPERTIES)
        except Exception:  # noqa: BLE001
            m.UpdatePropertyCache(strict=False)
            Chem.FastFindRings(m)
        m.UpdatePropertyCache(strict=False)
        conf = Chem.Conformer(m.GetNumAtoms())
        for k, p in enumerate(c["rmol"]["coords"]):
            conf.SetAtomPosition(k, p)
        m.AddConformer(conf, assignId=True)
        if mm:
            ff = rdForceFieldHelpers.MMFFGetMoleculeForceField(m, rdForceFieldHelpers.MMFFGetMoleculeProperties(m), ignoreInterfragInteractions=False)
        else:
            ff = AllChem.UFFGetMoleculeForceField(m, ignoreInterfragInteractions=False)
        for k in c["opts"]["constraints"]:
            if k["kind"] == "distance":
                (ff.MMFFAddDistanceConstraint if mm else ff.UFFAddDistanceConstraint)(k["i"], k["j"], k["relative"], k["min"], k["max"], k["k"])
            else:
                (ff.MMFFAddAngleConstraint if mm else ff.UFFAddAngleConstraint)(k["i"], k["j"], k["k_atom"], k["relative"], k["min"], k["max"], k["k"])
        ff.Initialize()
        conv = ff.Minimize(maxIts=2000)
        return np.array(ff.Positions()).reshape(-1, 3), ff.CalcEnergy(), conv == 0

    for c in ffs:  # replay check: the recorded graph + constraints reproduce tsff.minimize
        x, e, _ = replay(c, c["expected"]["ff"] == "MMFF94")
        assert np.abs(x - np.array(c["expected"]["coords"])).max() < 1e-9, c["name"]
        assert abs(e - c["expected"]["energy"]) < 1e-9
        # the UFF variant (forcefield "uff"), for the binding's UFF branch
        xu, eu, cu = replay(c, False)
        c["expectedUFF"] = {"coords": xu.tolist(), "energy": float(eu), "converged": bool(cu), "ff": "UFF"}
    (OUT / "ff.json").write_text(json.dumps(ffs))

    embeds = {
        "multi": [embed_case(s) for s in ("C=CC=C", "NC=O", "C[NH3+]", "C[C@H](N)O", "c1ccccc1O", "F/C=C/F")],
        "single": [embed_single_case("[*]CC(=O)N", True), embed_single_case("C=CC=C", False),
                   embed_single_case("[*]c1ccccc1", True)],
    }
    (OUT / "embed.json").write_text(json.dumps(embeds))

    bd = cs["butadiene"]
    heavy = [k for k, a in enumerate(bd["atoms"]) if a["el"] != "H"]
    hc = [[bd["atoms"][k][c] for c in "xyz"] for k in heavy]
    addhs = [addhs_case("butadiene_skeleton", [6, 6, 6, 6], hc, {(0, 1): 2.0, (1, 2): 1.0, (2, 3): 2.0}),
             addhs_case("formamide_skeleton", [7, 6, 8],
                        [[cs["formamide"]["atoms"][k][c] for c in "xyz"] for k in range(3)], {(0, 1): 1.0, (1, 2): 2.0})]
    (OUT / "addhs.json").write_text(json.dumps(addhs))

    (OUT / "bonds.json").write_text(json.dumps([bonds_case("formamide", 0), bonds_case("methylammonium", 1),
                                                bonds_case("butadiene", 0)]))

    parse = [parse_smiles_case("[CH2]C[NH3+]"), parse_smiles_case("c1ccc(O)cc1", False),
             parse_smiles_case("c1ccc(O)cc1", True), parse_smiles_case("C[N+](=O)[O-]"),
             parse_smiles_case("F/C=C/C[C@H](Cl)Br"), parse_molblock_case("NC=O"),
             parse_molblock_case("C[NH3+]")]
    cdx = ROOT / "talk" / "src" / "domino_michael_ts.cdxml"
    if cdx.exists():
        parse.append(parse_cdxml_case(cdx))
    (OUT / "parse.json").write_text(json.dumps(parse))

    (OUT / "molblock.json").write_text(json.dumps([molblock_case("butadiene"), molblock_case("da_endo_ts")]))
    print("wrote", OUT)


if __name__ == "__main__":
    main()
