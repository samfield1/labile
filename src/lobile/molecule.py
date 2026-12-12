"""The editor's molecule: atoms, coordinates, and float bond orders.

This is what goes over the wire between the browser and the server. Bond orders are floats
throughout (commitment 1). The only place an integer bond type appears is `to_rdkit`, which is an
interop boundary for RDKit operations that need valence (adding hydrogens, SMILES output), and
which rounds partial bonds explicitly and says so.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, rdDetermineBonds

from lobile.elements import covalent_radius, symbol_of, z_of


@dataclass(slots=True)
class Molecule:
    numbers: np.ndarray  # (n,) int atomic numbers
    coords: np.ndarray  # (n, 3) Angstrom
    bonds: dict[tuple[int, int], float] = field(default_factory=dict)  # 0-indexed, i < j
    charge: int = 0
    mult: int = 1
    title: str = ""

    # -- construction ------------------------------------------------------------

    def __post_init__(self) -> None:
        self.numbers = np.asarray(self.numbers, dtype=int)
        self.coords = np.asarray(self.coords, dtype=float).reshape(-1, 3)
        self.bonds = {(min(i, j), max(i, j)): float(o) for (i, j), o in self.bonds.items()}

    @property
    def n(self) -> int:
        return int(self.numbers.size)

    @property
    def uhf(self) -> int:
        return self.mult - 1

    @property
    def symbols(self) -> list[str]:
        return [symbol_of(int(z)) for z in self.numbers]

    def copy(self) -> Molecule:
        return Molecule(
            self.numbers.copy(), self.coords.copy(), dict(self.bonds), self.charge, self.mult,
            self.title,
        )

    def set_bond(self, i: int, j: int, order: float) -> None:
        key = (min(i, j), max(i, j))
        if order <= 0:
            self.bonds.pop(key, None)
        else:
            self.bonds[key] = float(order)

    def order(self, i: int, j: int) -> float:
        return self.bonds.get((min(i, j), max(i, j)), 0.0)

    # -- wire format -------------------------------------------------------------

    def to_json(self) -> dict:
        return {
            "atoms": [
                {"el": symbol_of(int(z)), "x": float(c[0]), "y": float(c[1]), "z": float(c[2])}
                for z, c in zip(self.numbers, self.coords)
            ],
            "bonds": [{"i": i, "j": j, "order": round(o, 4)} for (i, j), o in self.bonds.items()],
            "charge": self.charge,
            "mult": self.mult,
            "title": self.title,
        }

    @classmethod
    def from_json(cls, d: dict) -> Molecule:
        atoms = d.get("atoms", [])
        numbers = [z_of(a["el"]) for a in atoms]
        coords = [[a["x"], a["y"], a["z"]] for a in atoms]
        bonds = {(int(b["i"]), int(b["j"])): float(b["order"]) for b in d.get("bonds", [])}
        if "charge" not in d:
            raise ValueError("charge is required and is never inferred")
        return cls(
            np.array(numbers, dtype=int), np.array(coords, dtype=float).reshape(-1, 3), bonds,
            int(d["charge"]), int(d.get("mult", 1)), d.get("title", ""),
        )

    # -- file formats ------------------------------------------------------------

    def to_xyz(self, comment: str | None = None) -> str:
        lines = [str(self.n), comment if comment is not None else self.title]
        for s, c in zip(self.symbols, self.coords):
            lines.append(f"{s:<2} {c[0]:14.8f} {c[1]:14.8f} {c[2]:14.8f}")
        return "\n".join(lines) + "\n"

    @classmethod
    def from_xyz(cls, text: str, *, charge: int = 0, mult: int = 1, perceive: bool = True):
        lines = text.strip("\n").splitlines()
        n = int(lines[0].split()[0])
        title = lines[1].strip() if len(lines) > 1 else ""
        numbers, coords = [], []
        for line in lines[2 : 2 + n]:
            p = line.split()
            numbers.append(z_of(p[0]) if not p[0].isdigit() else int(p[0]))
            coords.append([float(v) for v in p[1:4]])
        mol = cls(np.array(numbers), np.array(coords), {}, charge, mult, title)
        if perceive:
            mol.perceive_bonds()
        return mol

    @classmethod
    def from_rdkit(cls, rd: Chem.Mol, conf_id: int = -1, title: str = "") -> Molecule:
        conf = rd.GetConformer(conf_id)
        numbers = [a.GetAtomicNum() for a in rd.GetAtoms()]
        coords = [list(conf.GetAtomPosition(i)) for i in range(rd.GetNumAtoms())]
        bonds = {}
        for b in rd.GetBonds():
            bonds[(b.GetBeginAtomIdx(), b.GetEndAtomIdx())] = float(b.GetBondTypeAsDouble())
        charge = Chem.GetFormalCharge(rd)
        unpaired = sum(a.GetNumRadicalElectrons() for a in rd.GetAtoms())
        return cls(np.array(numbers), np.array(coords), bonds, charge, unpaired + 1, title)

    def to_rdkit(self) -> Chem.Mol:
        """RDKit Mol with integer bond types. INTEROP ONLY.

        Partial bonds (< 0.5) are dropped and others are rounded to the nearest of 1, 1.5
        (aromatic), 2, 3. Use only for operations that need valence; never feed the result back
        as the bond table.
        """
        rw = Chem.RWMol()
        for z in self.numbers:
            a = Chem.Atom(int(z))
            a.SetNoImplicit(True)
            rw.AddAtom(a)
        for (i, j), o in self.bonds.items():
            if o < 0.5:
                continue
            if 1.25 <= o < 1.75:
                bt = Chem.BondType.AROMATIC
            else:
                bt = {1: Chem.BondType.SINGLE, 2: Chem.BondType.DOUBLE}.get(
                    round(o), Chem.BondType.TRIPLE if o >= 2.5 else Chem.BondType.SINGLE
                )
            rw.AddBond(int(i), int(j), bt)
        conf = Chem.Conformer(self.n)
        for k, c in enumerate(self.coords):
            conf.SetAtomPosition(k, c.tolist())
        rw.AddConformer(conf, assignId=True)
        mol = rw.GetMol()
        mol.UpdatePropertyCache(strict=False)
        return mol

    # -- perception --------------------------------------------------------------

    def perceive_bonds(self, tolerance: float = 1.2, orders: bool = True) -> None:
        """Connectivity from covalent radii; integer-ish orders from RDKit if it can.

        Orders here are a starting guess for the drawing, not a result. The authoritative float
        orders come from a calculation (Wiberg), see `engines.tb`.
        """
        self.bonds = {}
        r = np.array([covalent_radius(int(z)) for z in self.numbers])
        d = np.linalg.norm(self.coords[:, None] - self.coords[None], axis=-1)
        for i in range(self.n):
            for j in range(i + 1, self.n):
                if d[i, j] < tolerance * (r[i] + r[j]) and d[i, j] > 0.4:
                    self.bonds[(i, j)] = 1.0
        if not orders:
            return
        try:
            rw = Chem.RWMol()
            for z in self.numbers:
                rw.AddAtom(Chem.Atom(int(z)))
            conf = Chem.Conformer(self.n)
            for k, c in enumerate(self.coords):
                conf.SetAtomPosition(k, c.tolist())
            rw.AddConformer(conf)
            m = rw.GetMol()
            rdDetermineBonds.DetermineBonds(m, charge=self.charge)
            perceived = {}
            for b in m.GetBonds():
                perceived[(b.GetBeginAtomIdx(), b.GetEndAtomIdx())] = float(
                    b.GetBondTypeAsDouble()
                )
            if perceived:
                self.bonds = {(min(i, j), max(i, j)): o for (i, j), o in perceived.items()}
        except Exception:  # noqa: BLE001, S110 - RDKit raises bare exceptions on odd valences; keep the input bonds
            pass

    def fragments(self, min_order: float = 0.5) -> list[list[int]]:
        """Connected components over bonds with order >= min_order."""
        adj: dict[int, list[int]] = {i: [] for i in range(self.n)}
        for (i, j), o in self.bonds.items():
            if o >= min_order:
                adj[i].append(j)
                adj[j].append(i)
        seen, out = set(), []
        for s in range(self.n):
            if s in seen:
                continue
            stack, comp = [s], []
            seen.add(s)
            while stack:
                a = stack.pop()
                comp.append(a)
                for b in adj[a]:
                    if b not in seen:
                        seen.add(b)
                        stack.append(b)
            out.append(sorted(comp))
        return out

    def add_hydrogens(self) -> Molecule:
        """Saturate open valences with H placed by RDKit. Keeps existing coordinates."""
        rd = self.to_rdkit()
        for a in rd.GetAtoms():
            a.SetNoImplicit(False)
        try:
            Chem.SanitizeMol(rd)
        except Exception:  # noqa: BLE001
            rd.UpdatePropertyCache(strict=False)
        rdh = Chem.AddHs(rd, addCoords=True)
        new = self.copy()
        conf = rdh.GetConformer()
        for idx in range(rd.GetNumAtoms(), rdh.GetNumAtoms()):
            a = rdh.GetAtomWithIdx(idx)
            heavy = a.GetNeighbors()[0].GetIdx()
            p = conf.GetAtomPosition(idx)
            new.numbers = np.append(new.numbers, 1)
            new.coords = np.vstack([new.coords, [p.x, p.y, p.z]])
            new.bonds[(heavy, new.n - 1)] = 1.0
        return new


def from_smiles(smiles: str, *, seed: int = 0xC0FFEE, n_confs: int = 10) -> Molecule:
    """SMILES to a 3D Molecule via ETKDG + MMFF. Multi-fragment SMILES are spread apart."""
    rd = Chem.MolFromSmiles(smiles)
    if rd is None:
        raise ValueError(f"RDKit could not parse SMILES: {smiles!r}")
    rdh = Chem.AddHs(rd)
    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    ids = list(AllChem.EmbedMultipleConfs(rdh, numConfs=n_confs, params=params))
    if not ids:
        raise ValueError("ETKDG could not embed this molecule")
    best = ids[0]
    try:
        res = AllChem.MMFFOptimizeMoleculeConfs(rdh, maxIters=500)
        ok = [(e, cid) for cid, (flag, e) in zip(ids, res) if flag == 0]
        if ok:
            best = min(ok)[1]
    except Exception:  # noqa: BLE001, S110 - fall back to the first conformer
        pass
    Chem.Kekulize(rdh, clearAromaticFlags=False)
    mol = Molecule.from_rdkit(rdh, best, title=smiles)
    # aromatic bonds as 1.5 is the honest float; RDKit already reports that
    frags = mol.fragments()
    if len(frags) > 1:
        offset = 0.0
        for comp in frags:
            c = mol.coords[comp]
            c = c - c.mean(axis=0)
            span = np.ptp(c[:, 0]) if len(comp) > 1 else 0.0
            c[:, 0] += offset + span / 2
            mol.coords[comp] = c
            offset += span + 3.5
    return mol


def load(path: str | Path, *, charge: int | None = None, mult: int = 1) -> Molecule:
    """Read xyz, mol, sdf, mol2, pdb or cdxml. Charge from the file only where the file has it."""
    p = Path(path)
    suf = p.suffix.lower()
    text = p.read_text(errors="replace")
    return loads(text, suf.lstrip("."), charge=charge, mult=mult, title=p.stem)


def loads(text: str, fmt: str, *, charge: int | None = None, mult: int = 1, title: str = ""):
    fmt = fmt.lower()
    if fmt == "xyz":
        return Molecule.from_xyz(text, charge=charge or 0, mult=mult)
    if fmt in ("mol", "sdf", "mdl"):
        rd = Chem.MolFromMolBlock(text, removeHs=False, sanitize=True)
    elif fmt == "mol2":
        rd = Chem.MolFromMol2Block(text, removeHs=False)
    elif fmt == "pdb":
        rd = Chem.MolFromPDBBlock(text, removeHs=False)
    elif fmt == "cdxml":
        mols = [m for m in Chem.MolsFromCDXML(text, sanitize=True, removeHs=False) if m]
        if not mols:
            raise ValueError("no readable fragment in CDXML")
        combo = mols[0]
        for m in mols[1:]:
            combo = Chem.CombineMols(combo, m)
        smi = Chem.MolToSmiles(combo)
        mol = from_smiles(smi)
        if charge is not None:
            mol.charge = charge
        return mol
    elif fmt in ("smi", "smiles"):
        return from_smiles(text.strip().split()[0])
    else:
        raise ValueError(f"unsupported format {fmt!r}")
    if rd is None:
        raise ValueError(f"RDKit could not read the {fmt} block")
    if rd.GetNumConformers() == 0 or not rd.GetConformer().Is3D():
        rd = Chem.AddHs(rd)
        AllChem.EmbedMolecule(rd, randomSeed=0xC0FFEE)
        AllChem.MMFFOptimizeMolecule(rd)
    Chem.Kekulize(rd, clearAromaticFlags=False)
    mol = Molecule.from_rdkit(rd, title=title)
    if charge is not None:
        mol.charge = charge
    mol.mult = mult if mult else mol.mult
    return mol
