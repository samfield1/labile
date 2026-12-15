"""Goldens for the structure-prep port (app/src/engine/{molecule,prep,ffmin}.ts), from the Python
reference (labile.molecule, labile.tsff, labile.server) with RDKit 2026.09.3.

Writes tests/goldens/prep/{ffmin,smiles,loads,addh,fragment,export}.json. Each case stores the exact
input (so vitest replays only the TS call) and what the reference returned, or {"error": message}.

Run: `uv run python tools/goldens/prep_goldens.py`
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

_HERE = Path(__file__).resolve().parent
sys.path.append(str(_HERE))
import cases  # noqa: E402
from fastapi import HTTPException  # noqa: E402
from rdkit import Chem  # noqa: E402
from rdkit.Chem import AllChem  # noqa: E402

from labile import server  # noqa: E402
from labile.molecule import Molecule  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "tests" / "goldens" / "prep"


def dump(name: str, obj) -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / f"{name}.json").write_text(json.dumps(obj, indent=None, separators=(",", ":")))
    print(name, (OUT / f"{name}.json").stat().st_size, "bytes")


def attempt(fn):
    try:
        return fn()
    except HTTPException as e:
        return {"error": str(e.detail)}
    except Exception as e:  # noqa: BLE001
        return {"error": str(e)}


# -- ffmin ----------------------------------------------------------------------------------------


def ffmin() -> list[dict]:
    c = cases.load()
    rng = np.random.default_rng(0)
    todo = {
        "da_endo_ts": c["da_endo_ts"],
        "michael_ts": c["michael_ts"],
        "butadiene": c["butadiene"],
        "allyl": c["allyl"],
        "da_endo_ts_perturbed": None,
        "michael_ts_perturbed": None,
    }
    for base in ("da_endo_ts", "michael_ts"):
        d = json.loads(json.dumps(c[base]))
        for a in d["atoms"]:
            for k in "xyz":
                a[k] += 0.1 * float(rng.standard_normal())
        todo[f"{base}_perturbed"] = d
    out = []
    for name, d in todo.items():
        res = server._run_job("ffmin", {"molecule": d}, lambda m: None)
        out.append({"name": name, "molecule": d, "expected": {
            "coords": [[a["x"], a["y"], a["z"]] for a in res["molecule"]["atoms"]],
            "bonds": res["molecule"]["bonds"], "charge": res["molecule"]["charge"],
            "mult": res["molecule"]["mult"], "title": res["molecule"]["title"],
            "converged": res["converged"], "method": res["method"], "note": res["note"]}})
        print("ffmin", name, res["method"])
    return out


# -- smiles ---------------------------------------------------------------------------------------


def smiles() -> list[dict]:
    out = []
    for s in ["C=CC=C", "NC=O", "C[NH3+]", "[CH2]C=C", "CC(=O)[O-].[Na+]", "c1ccccc1O",
              "C[C@H](N)C(=O)O", "F/C=C/F", "[Fe]", "C(C"]:
        out.append({"body": {"smiles": s}, "expected": attempt(lambda s=s: server.smiles({"smiles": s}))})
    out.append({"body": {"smiles": "C[NH3+]", "charge": 5},
                "expected": server.smiles({"smiles": "C[NH3+]", "charge": 5})})
    return out


# -- loads ----------------------------------------------------------------------------------------


def molblock_3d_charged() -> str:
    rd = Chem.AddHs(Chem.MolFromSmiles("C[NH3+]"))
    AllChem.EmbedMolecule(rd, randomSeed=0xC0FFEE)
    AllChem.MMFFOptimizeMolecule(rd)
    return Chem.MolToMolBlock(rd)


def molblock_2d() -> str:
    rd = Chem.MolFromSmiles("C[C@H](N)C(=O)O")
    AllChem.Compute2DCoords(rd)
    Chem.WedgeMolBonds(rd, rd.GetConformer())
    return Chem.MolToMolBlock(rd)


def molblock_allyl() -> str:
    rd = Chem.AddHs(Chem.MolFromSmiles("[CH2]C=C"))
    AllChem.EmbedMolecule(rd, randomSeed=0xC0FFEE)
    return Chem.MolToMolBlock(rd)


MOL2_FORMAMIDE = """@<TRIPOS>MOLECULE
formamide
 6 5 0 0 0
SMALL
NO_CHARGES

@<TRIPOS>ATOM
      1 C1          0.0000    0.0000    0.0000 C.2     1  LIG1        0.0000
      2 O1          1.2100    0.0000    0.0000 O.2     1  LIG1        0.0000
      3 N1         -0.7000    1.1500    0.0000 N.am    1  LIG1        0.0000
      4 H1         -0.5300   -0.9400    0.0000 H       1  LIG1        0.0000
      5 H2         -0.2000    2.0200    0.0000 H       1  LIG1        0.0000
      6 H3         -1.7000    1.1500    0.0000 H       1  LIG1        0.0000
@<TRIPOS>BOND
     1     1     2    2
     2     1     3   am
     3     1     4    1
     4     3     5    1
     5     3     6    1
"""


def pdb_formamide() -> str:
    rd = Chem.AddHs(Chem.MolFromSmiles("NC=O"))
    AllChem.EmbedMolecule(rd, randomSeed=0xC0FFEE)
    AllChem.MMFFOptimizeMolecule(rd)
    return Chem.MolToPDBBlock(rd)


def loads() -> list[dict]:
    c = cases.load()
    form = Molecule.from_json(c["formamide"])
    methyl = Molecule.from_json(c["methylammonium"])
    allyl = Molecule.from_json(c["allyl"])
    cdxml = (ROOT / "talk" / "src" / "domino_michael_ts.cdxml").read_text()
    bodies = [
        {"text": form.to_xyz(), "fmt": "xyz", "charge": 0},
        {"text": methyl.to_xyz(), "fmt": "xyz", "charge": 1},
        {"text": allyl.to_xyz(), "fmt": "xyz", "charge": 0, "mult": 2},
        {"text": form.to_xyz(), "fmt": "xyz"},
        {"text": molblock_3d_charged(), "fmt": "mol", "title": "ammonium"},
        {"text": molblock_3d_charged(), "fmt": "sdf", "charge": 2, "title": "ammonium"},
        {"text": molblock_2d(), "fmt": "mol", "title": "alanine"},
        {"text": molblock_allyl(), "fmt": "mol", "mult": 0},
        {"text": molblock_allyl(), "fmt": "mol"},
        {"text": MOL2_FORMAMIDE, "fmt": "mol2", "title": "formamide"},
        {"text": pdb_formamide(), "fmt": "pdb", "title": "formamide"},
        {"text": cdxml, "fmt": "cdxml"},
        {"text": cdxml, "fmt": "cdxml", "charge": 0},
        {"text": "CCO ethanol\n", "fmt": "smi"},
        {"text": "garbage", "fmt": "mol"},
        {"text": "x", "fmt": "cif"},
    ]
    out = []
    for b in bodies:
        out.append({"body": b, "expected": attempt(lambda b=b: server.load(dict(b)))})
        e = out[-1]["expected"]
        print("loads", b["fmt"], e.get("error") or (len(e["atoms"]), e["charge"], e["mult"]))
    return out


# -- addh -----------------------------------------------------------------------------------------


def addh() -> list[dict]:
    out = []
    # heavy-atom skeletons with coordinates: a bent propanal chain (O=C-C-C), an amide, a benzene
    ring = [[1.397 * np.cos(k * np.pi / 3), 1.397 * np.sin(k * np.pi / 3), 0.0] for k in range(6)]
    skel = {
        "propanal": ([8, 6, 6, 6], [[0, 0, 0], [1.21, 0, 0], [1.9, 1.2, 0], [3.4, 1.2, 0.3]],
                     {(0, 1): 2.0, (1, 2): 1.0, (2, 3): 1.0}),
        "formamide_heavy": ([6, 8, 7], [[0, 0, 0], [1.21, 0, 0], [-0.7, 1.15, 0]],
                            {(0, 1): 2.0, (0, 2): 1.0}),
        "benzene_heavy": ([6] * 6, ring, {(k, (k + 1) % 6): 1.5 for k in range(6)}),
        "ts_partial": ([6, 6, 6, 6], [[0, 0, 0], [1.4, 0, 0], [2.2, 1.2, 0], [3.0, 2.3, 0.4]],
                       {(0, 1): 1.0, (1, 2): 2.0, (2, 3): 0.5}),
    }
    for name, (z, xyz, b) in skel.items():
        m = Molecule(np.array(z), np.array(xyz, float), {(min(i, j), max(i, j)): o for (i, j), o in b.items()},
                     0, 1, name)
        res = m.add_hydrogens().to_json()
        out.append({"name": name, "molecule": m.to_json(), "expected": res})
        print("addh", name, len(z), "->", len(res["atoms"]))
    return out


# -- fragment -------------------------------------------------------------------------------------


def fragment() -> list[dict]:
    out = []
    for s in ["c1ccccc1", "[*]C(=O)O", "  C[*]  ", "[*]CC[*]", "C(C", "OC(=O)[*]", "[NH3+]CC"]:
        out.append({"body": {"smiles": s}, "expected": attempt(lambda s=s: server.fragment({"smiles": s}))})
        e = out[-1]["expected"]
        print("fragment", repr(s), e.get("error") or (e["dummy"], e["anchor"], len(e["molecule"]["atoms"])))
    return out


# -- graphs (embed._rdkit_graph) ------------------------------------------------------------------


def _rmol_graph(m: Chem.Mol) -> dict:
    atoms = []
    for a in m.GetAtoms():
        d = {"z": a.GetAtomicNum()}
        if a.GetFormalCharge():
            d["chg"] = a.GetFormalCharge()
        if a.GetNoImplicit():
            d["noImplicit"] = True
        atoms.append(d)
    bonds = [{"i": b.GetBeginAtomIdx(), "j": b.GetEndAtomIdx(), "type": float(b.GetBondTypeAsDouble())}
             for b in m.GetBonds()]
    return {"atoms": atoms, "bonds": bonds}


def graphs() -> list[dict]:
    """_rdkit_graph as built, captured at the SanitizeMol call (before aromaticity perception)."""
    from labile.embed import _rdkit_graph

    c = cases.load()
    ring = {(k, (k + 1) % 6): 1.5 for k in range(6)}
    ring = {(min(i, j), max(i, j)): o for (i, j), o in ring.items()}
    mols = {
        "da_endo_ts": Molecule.from_json(c["da_endo_ts"]),
        "michael_ts": Molecule.from_json(c["michael_ts"]),
        "butadiene": Molecule.from_json(c["butadiene"]),
        "methylammonium": Molecule.from_json(c["methylammonium"]),
        # benzene drawn as 1.5s plus an off-ring 1.5 (the diene centre of a TS) and a spur
        "arom_ring_and_offring": Molecule(
            np.arange(9) * 0 + 6, np.zeros((9, 3)),
            {**ring, (0, 6): 1.0, (6, 7): 1.5, (7, 8): 1.5}),
        # nitromethane drawn N=O, N-O: N valence 4 -> +1, terminal O val 1 -> -1
        "nitro": Molecule(np.array([6, 7, 8, 8]), np.zeros((4, 3)), {(0, 1): 1.0, (1, 2): 2.0, (1, 3): 1.0}),
        "alkyne_halfbond": Molecule(np.array([6, 6, 6, 6]), np.zeros((4, 3)),
                                    {(0, 1): 3.0, (1, 2): 1.0, (2, 3): 0.5, (0, 3): 2.5}),
    }
    out = []
    for name, m in mols.items():
        for kekule in (False, True):
            cap = {}
            real = Chem.SanitizeMol

            def sanitize(mm, *a, _cap=cap, _real=real, **k):
                _cap.setdefault("g", _rmol_graph(mm))
                return _real(mm, *a, **k)

            Chem.SanitizeMol = sanitize
            try:
                _rdkit_graph(m, kekule=kekule)
            finally:
                Chem.SanitizeMol = real
            out.append({"name": name, "kekule": kekule, "molecule": m.to_json() | {"bonds": [
                {"i": i, "j": j, "order": o} for (i, j), o in m.bonds.items()]}, "expected": cap["g"]})
    return out


# -- export ---------------------------------------------------------------------------------------


def export() -> list[dict]:
    c = cases.load()
    out = []
    for name in ["formamide", "da_endo_ts", "methylammonium"]:
        d = c[name]
        txt = server.export({"molecule": d, "fmt": "mol"}).body.decode()
        out.append({"name": name, "molecule": d, "expected": txt})
    return out


if __name__ == "__main__":
    dump("ffmin", ffmin())
    dump("smiles", smiles())
    dump("loads", loads())
    dump("addh", addh())
    dump("fragment", fragment())
    dump("export", export())
    dump("graphs", graphs())
