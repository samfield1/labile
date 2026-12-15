"""A known hard case for labile: the domino Michael / intramolecular aldol from
Ninomiya, Nagasawa, Iwabuchi, Chem. Sci. 2025, 16, 15707 (doi:10.1039/d5sc04197j), as drawn on
slide 2 of the talk (talk/src/domino_michael_ts.cdxml).

Five structures: the enol SM, the kinetic and thermal aldol TSs, and the two carbinol epimers.
The kinetic product has the new OH axial, the thermal product equatorial (read off the
perspective drawings; the CDXML carries no parseable stereo at that carbon).

Every structure goes through the same code the app runs (server._run_job: 'ffmin' then 'gfnts'),
so the stored energies carry the app's method label and compare directly with anything a user
computes. Each TS is built from its own product: the new C-C bond becomes 0.5, the enol and
carbonyl bonds 1.5, and the proton goes back to the enol oxygen, matching the drawn TS.

Run:  uv run python examples/domino_michael/build.py
Out:  src/labile/web/examples/domino_michael.json (listed in examples/index.json; keeps its "meta" block)
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit.Chem import rdFMCS

from labile import server
from labile.molecule import Molecule, from_smiles

OUT = Path(__file__).resolve().parents[2] / "src" / "labile" / "web" / "examples" / "domino_michael.json"
META = json.loads((OUT).read_text())["meta"] if OUT.exists() else {}  # citation and note, edited by hand
SM = "[H]C(=O)CC[C@]1(C([H])=O)C(O)=C(C)CC[C@@]1([H])C(=C)C"
PRODUCT = "[H]C(=O)[C@]12CC[C{s}H](O)[C@](C)(CC[C@@]1([H])C(=C)C)C2=O"
EPIMER = {"kinetic": "@@", "thermal": "@"}  # @@: OH axial, @: OH equatorial (checked in 3D)
SEEDS = (11, 23, 37, 51)


def run(op: str, mol: Molecule) -> dict:
    msg = {"molecule": mol.to_json(), "method": "GFN2-xTB", "solvent": None, "restraints": [], "params": {}}
    return server._run_job(op, msg, lambda _d: None)


def relax(mol: Molecule) -> tuple[Molecule, dict]:
    """Minimize then GFN TS, exactly the app's two buttons."""
    m = Molecule.from_json(run("ffmin", mol)["molecule"])
    res = run("gfnts", m)
    return Molecule.from_json(res["molecule"]), res


def best_conformer(smiles: str) -> tuple[Molecule, dict]:
    out = [relax(from_smiles(smiles, seed=s)) for s in SEEDS]
    return min(out, key=lambda t: t[1]["energy_hartree"])


def aldol_atoms(smiles: str) -> tuple[int, ...]:
    """Product atom indices: carbinol C, its O, C(Me), ketone C, the O-H hydrogen, ketone O."""
    rd = Chem.AddHs(Chem.MolFromSmiles(smiles))  # same atom order as from_smiles
    patt = Chem.MolFromSmarts("[H:5][OX2:2][CH1;R:1][CX4;H0;R:3][CX3;R:4]=[OX1:6]")
    hit = dict(zip([a.GetAtomMapNum() for a in patt.GetAtoms()], rd.GetSubstructMatch(patt)))
    return tuple(hit[i] for i in (1, 2, 3, 4, 5, 6))


def sm_from_ts(ts: Molecule, smiles: str) -> Molecule:
    """The reactive SM conformer: the TS with the forming C-C bond removed (aldehyde, enol C=C,
    enol O-H restored), relaxed to its nearest minimum. Keeps the tether where it reacts."""
    c, o, q, k, _h, ok = aldol_atoms(smiles)
    m = ts.copy()
    key = lambda i, j: (min(i, j), max(i, j))
    m.bonds.pop(key(c, q))
    m.bonds[key(c, o)] = 2.0
    m.bonds[key(q, k)] = 2.0
    m.bonds[key(k, ok)] = 1.0
    return m


def ts_from_product(prod: Molecule, smiles: str) -> Molecule:
    """Undo the aldol on the product geometry: C-C 0.5, C-O(H) and C=O 1.5, H back on the enol O."""
    c, o, q, k, h, ok = aldol_atoms(smiles)
    m = prod.copy()
    b = m.bonds
    key = lambda i, j: (min(i, j), max(i, j))
    b.pop(key(o, h))
    b[key(c, q)] = 0.5   # forming C-C
    b[key(c, o)] = 1.5   # aldehyde C=O becoming alkoxide C-O
    b[key(q, k)] = 1.5   # enol C=C becoming single
    b[key(k, ok)] = 1.5  # enol C-OH becoming ketone C=O
    b[key(ok, h)] = 1.0  # proton on the enol oxygen, as drawn
    x = m.coords
    u = x[ok] - x[k]
    x[h] = x[ok] + 0.97 * u / np.linalg.norm(u)
    m.coords = x
    m.title = ""
    return m


def _graph(mol: Molecule) -> Chem.Mol:
    """Heavy-atom connectivity only (orders ignored), so SM, TS and products share one MCS."""
    rw = Chem.RWMol()
    for z in mol.numbers:
        rw.AddAtom(Chem.Atom(int(z)))
    for (i, j), o in mol.bonds.items():
        if o >= 0.85 and mol.numbers[i] > 1 and mol.numbers[j] > 1:
            rw.AddBond(int(i), int(j), Chem.BondType.SINGLE)
    return rw.GetMol()


def align(mol: Molecule, ref: Molecule) -> Molecule:
    """Superimpose mol onto ref (Kabsch) over the heavy atoms of their maximum common substructure,
    so flipping between snapshots only moves the atoms that actually change."""
    a, b = _graph(ref), _graph(mol)
    for g in (a, b):
        g.UpdatePropertyCache(strict=False)
    mcs = rdFMCS.FindMCS([a, b], bondCompare=rdFMCS.BondCompare.CompareAny, ringMatchesRingOnly=False,
                         atomCompare=rdFMCS.AtomCompare.CompareElements, timeout=10)
    q = Chem.MolFromSmarts(mcs.smartsString)
    ia, ib = a.GetSubstructMatch(q), b.GetSubstructMatch(q)
    # fit on the rigid part only: ref ring atoms and their direct heavy neighbours (the tether that
    # closes the new ring is floppy in the SM and would drag the fit)
    a.UpdatePropertyCache(strict=False)
    Chem.FastFindRings(a)
    ring = {i for r in a.GetRingInfo().AtomRings() for i in r}
    core = ring | {n.GetIdx() for i in ring for n in a.GetAtomWithIdx(i).GetNeighbors()}
    pairs = [(x, y) for x, y in zip(ia, ib) if x in core]
    ia, ib = [x for x, _ in pairs], [y for _, y in pairs]
    P, Q = mol.coords[list(ib)], ref.coords[list(ia)]
    pc, qc = P.mean(0), Q.mean(0)
    u, _, vt = np.linalg.svd((P - pc).T @ (Q - qc))
    d = np.sign(np.linalg.det(u @ vt))
    R = u @ np.diag([1, 1, d]) @ vt
    out = mol.copy()
    out.coords = (mol.coords - pc) @ R + qc
    rms = np.sqrt((((P - pc) @ R + qc - Q) ** 2).sum(1).mean())
    print(f"  aligned {mol.title or '?'} on {len(ia)} ring-core heavy atoms, rms {rms:.2f} A")
    return out


def main() -> None:
    entries = []

    def add(name: str, mol: Molecule, res: dict, role: str) -> None:
        mol.title = name
        entries.append({"name": name, "role": role, "molecule": mol.to_json(),
                        "energy": res["energy_hartree"], "method": res["method"], "solvent": None})
        print(f"{name:14s} E = {res['energy_hartree']:.6f} Eh  [{res['method']}]")

    _sm_global, r_global = best_conformer(SM)
    prods = {}
    for kind, tag in EPIMER.items():
        smi = PRODUCT.format(s=tag)
        p, r = best_conformer(smi)
        prods[kind] = (p, r, smi)
    tss = {}
    for kind in ("kinetic", "thermal"):
        p, _, smi = prods[kind]
        tss[kind] = relax(ts_from_product(p, smi))
    # SM shown in its reactive conformer (from the kinetic TS), so flipping SM <-> TS only moves
    # the atoms that react; report how far it sits above the lowest SM conformer we found
    sm, r = relax(sm_from_ts(tss["kinetic"][0], prods["kinetic"][2]))
    gap = 627.509474 * (r["energy_hartree"] - r_global["energy_hartree"])
    print(f"reactive SM conformer is {gap:+.1f} kcal/mol vs the lowest of {len(SEEDS)} SM conformers")
    add("SM (enol)", sm, r, "sm")
    for kind in ("kinetic", "thermal"):
        add(f"{kind} TS", *tss[kind], f"ts_{kind}")
    for kind in ("kinetic", "thermal"):
        p, r, _ = prods[kind]
        add(f"{kind} product", p, r, f"p_{kind}")

    # everything superimposed on the SM, the SM itself centred on its principal axes
    sm0 = Molecule.from_json(entries[0]["molecule"])
    x = sm0.coords - sm0.coords.mean(0)
    sm0.coords = x @ np.linalg.svd(x, full_matrices=False)[2].T
    entries[0]["molecule"] = sm0.to_json()
    for e in entries[1:]:
        m = Molecule.from_json(e["molecule"])
        e["molecule"] = align(m, sm0).to_json()

    e0 = entries[0]["energy"]
    for e in entries:
        print(f"  {e['name']:14s} {627.509474 * (e['energy'] - e0):+7.1f} kcal/mol vs SM")
    OUT.write_text(json.dumps({
        "title": "Domino Michael / aldol: kinetic vs thermal", "show": "sm", "meta": META,
        "entries": entries}, indent=1))
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
