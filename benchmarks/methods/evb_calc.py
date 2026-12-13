"""Two-state EVB (Warshel) and SEAM (Jensen) on MMFF94 diabats, as ASE calculators.

Diabats: MMFF94 (RDKit) for the reactant graph and for the product graph, at the same coordinates.
  EVB:  E = (E_R + E_P)/2 - sqrt(((E_R - E_P)/2)^2 + H12^2), constant coupling H12 (eV), plus an
        offset on the product diabat (dE_P) so the two surfaces share a zero; both are the fit knobs.
  SEAM: the TS is the minimum of the crossing seam E_R = E_P (no coupling); `SeamObjective`
        gives the penalty function whose minimum is that point.
Graphs come from a TS geometry plus the list of forming/breaking pairs.
"""
import numpy as np
from ase.calculators.calculator import Calculator, all_changes
from rdkit import Chem
from rdkit.Chem import rdDetermineBonds
from rdkit.Chem import rdForceFieldHelpers as FFH

KCAL_EV = 0.0433641043


def graphs_from_ts(symbols, xyz, pairs, charge=0, product_has=None):
    """Reactant and product RDKit mols from a TS: connectivity by distance with every partial pair
    removed, then each pair assigned to reactant or product side. `product_has` = pairs bonded in
    the product (default: all pairs, i.e. forming bonds; breaking bonds must be listed explicitly)."""
    product_has = set(map(tuple, product_has if product_has is not None else pairs))
    xyzblock = f"{len(symbols)}\n\n" + "".join(f"{s} {p[0]} {p[1]} {p[2]}\n" for s, p in zip(symbols, xyz))
    base = Chem.MolFromXYZBlock(xyzblock)
    rdDetermineBonds.DetermineConnectivity(base, useHueckel=False)
    out = []
    for side in ("R", "P"):
        m = Chem.RWMol(base)
        for i, j in pairs:
            b = m.GetBondBetweenAtoms(int(i), int(j))
            want = ((i, j) in product_has or (j, i) in product_has) == (side == "P")
            if b and not want:
                m.RemoveBond(int(i), int(j))
            if want and not b:
                m.AddBond(int(i), int(j), Chem.BondType.SINGLE)
        m = m.GetMol()
        rdDetermineBonds.DetermineBondOrders(m, charge=charge, allowChargedFragments=True)
        Chem.SanitizeMol(m)
        out.append(m)
    return out


class _MMFF:
    def __init__(self, mol):
        self.mol = Chem.Mol(mol)
        self.props = FFH.MMFFGetMoleculeProperties(self.mol)
        if self.props is None:
            raise ValueError("MMFF94 cannot type this graph")

    def eg(self, x):
        conf = self.mol.GetConformer()
        for i, p in enumerate(x):
            conf.SetAtomPosition(i, p.tolist())
        ff = FFH.MMFFGetMoleculeForceField(self.mol, self.props, nonBondedThresh=100.0, ignoreInterfragInteractions=False)
        e = ff.CalcEnergy() * KCAL_EV
        g = np.array(ff.CalcGrad()).reshape(-1, 3) * KCAL_EV
        return e, g


class EVB(Calculator):
    implemented_properties = ("energy", "forces")

    def __init__(self, mol_r, mol_p, h12=0.5, de_p=0.0, **kw):
        super().__init__(**kw)
        self.r, self.p, self.h12, self.de_p = _MMFF(mol_r), _MMFF(mol_p), h12, de_p

    def calculate(self, atoms=None, properties=("energy",), system_changes=all_changes):
        super().calculate(atoms, properties, system_changes)
        x = self.atoms.positions
        er, gr = self.r.eg(x)
        ep, gp = self.p.eg(x)
        ep += self.de_p
        d = 0.5 * (er - ep)
        s = np.sqrt(d * d + self.h12 ** 2)
        e = 0.5 * (er + ep) - s
        g = 0.5 * (gr + gp) - (d / s) * 0.5 * (gr - gp)
        self.results = {"energy": e, "forces": -g, "diabats": (er, ep)}


class SeamObjective:
    """Jensen's SEAM: minimise E_R subject to E_R = E_P via a quadratic penalty.
    Returns (f, grad) for f = (E_R + E_P)/2 + k (E_R - E_P)^2."""

    def __init__(self, mol_r, mol_p, de_p=0.0, k=50.0):
        self.r, self.p, self.de_p, self.k = _MMFF(mol_r), _MMFF(mol_p), de_p, k

    def __call__(self, x):
        er, gr = self.r.eg(x)
        ep, gp = self.p.eg(x)
        ep += self.de_p
        d = er - ep
        return 0.5 * (er + ep) + self.k * d * d, 0.5 * (gr + gp) + 2 * self.k * d * (gr - gp), d
