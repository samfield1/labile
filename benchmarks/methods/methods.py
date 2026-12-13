"""ASE calculators for each candidate method, by name (gas phase)."""
import os
import subprocess
import tempfile

import numpy as np
from ase.calculators.calculator import Calculator, all_changes

HARTREE_EV = 27.211386245988
BOHR = 0.52917721092


class TBLite(Calculator):
    implemented_properties = ("energy", "forces")

    def __init__(self, method, charge=0, **kw):
        super().__init__(**kw); self.method, self.charge = method, charge

    def calculate(self, atoms=None, properties=("energy",), system_changes=all_changes):
        super().calculate(atoms, properties, system_changes)
        from tblite.interface import Calculator as T
        c = T(self.method, self.atoms.numbers, self.atoms.positions / BOHR, charge=self.charge)
        c.set("verbosity", 0)
        r = c.singlepoint()
        self.results = {"energy": r.get("energy") * HARTREE_EV, "forces": -r.get("gradient") * HARTREE_EV / BOHR}


class GFNFF(Calculator):
    """GFN-FF via the xtb binary; topology from the first call (the reference TS geometry)."""
    implemented_properties = ("energy", "forces")

    def __init__(self, charge=0, **kw):
        super().__init__(**kw); self.charge = charge; self.d = tempfile.mkdtemp(prefix="gfnff_")

    def calculate(self, atoms=None, properties=("energy",), system_changes=all_changes):
        super().calculate(atoms, properties, system_changes)
        from ase.io import write
        write(os.path.join(self.d, "in.xyz"), self.atoms)
        subprocess.run(["xtb", "in.xyz", "--gfnff", "--grad", "--chrg", str(self.charge)], cwd=self.d,
                       capture_output=True, check=True, env={**os.environ, "OMP_NUM_THREADS": "1"})
        lines = open(os.path.join(self.d, "gradient")).read().split("$end")[0].splitlines()
        n = len(self.atoms)
        e = float(lines[1].split()[6])
        g = np.array([[float(v.replace("D", "E")) for v in ln.split()] for ln in lines[2 + n: 2 + 2 * n]])
        os.remove(os.path.join(self.d, "gradient"))
        self.results = {"energy": e * HARTREE_EV, "forces": -g * HARTREE_EV / BOHR}


class FairChem(Calculator):
    """OMol25-trained models through fairchem (UMA task 'omol', or an OMol25 eSEN checkpoint).
    Charge and spin multiplicity go in through atoms.info, which is how fairchem reads them.
    Gated weights: needs a Hugging Face login with access to facebook/UMA or facebook/OMol25."""
    implemented_properties = ("energy", "forces")
    _units = {}

    def __init__(self, model, charge=0, mult=1, **kw):
        super().__init__(**kw)
        self.model, self.charge, self.mult = model, charge, mult

    def _inner(self):
        if self.model not in FairChem._units:
            from fairchem.core import FAIRChemCalculator, pretrained_mlip
            unit = pretrained_mlip.get_predict_unit(self.model, device="cpu")
            FairChem._units[self.model] = FAIRChemCalculator(unit, task_name="omol")
        return FairChem._units[self.model]

    def calculate(self, atoms=None, properties=("energy",), system_changes=all_changes):
        super().calculate(atoms, properties, system_changes)
        at = self.atoms.copy()
        at.info.update({"charge": self.charge, "spin": self.mult})
        at.calc = self._inner()
        self.results = {"energy": float(at.get_potential_energy()), "forces": at.get_forces().copy()}


def get(name, charge=0):
    if name.startswith("fairchem:"):  # e.g. fairchem:uma-s-1p1
        return FairChem(name.split(":", 1)[1], charge)
    if name in ("GFN2-xTB", "GFN1-xTB"):
        return TBLite(name, charge)
    if name == "GFN-FF":
        return GFNFF(charge)
    if name == "AIMNet2":
        from aimnet.calculators import AIMNet2ASE
        return AIMNet2ASE("aimnet2", charge=charge)
    if name == "MACE-OFF23-M":
        from mace.calculators import mace_off
        return mace_off(model="medium", device="cpu", default_dtype="float64")
    if name == "ANI-2x":
        import torchani
        return torchani.models.ANI2x().ase()
    raise KeyError(name)


ELEMENTS = {"ANI-2x": {1, 6, 7, 8, 9, 16, 17}, "MACE-OFF23-M": {1, 6, 7, 8, 9, 15, 16, 17, 35, 53},
            "AIMNet2": {1, 5, 6, 7, 8, 9, 14, 15, 16, 17, 33, 34, 35, 53}}
NEUTRAL_ONLY = {"ANI-2x", "MACE-OFF23-M"}
