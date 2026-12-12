"""Run ON the GPU box: Sella TS refinement at M06-2X-D3(0)/def2-SVP (+SMD acetonitrile if
available) with GPU4PySCF, starting from a lobile GFN2 TS guess. Writes <out>.xyz and <out>.json.

    python dft_ts.py guess.xyz out_prefix [--charge 0] [--mult 1] [--basis def2-svp] [--steps 60]
"""
import argparse, json, time
import numpy as np
from ase import Atoms
from ase.calculators.calculator import Calculator, all_changes
from ase.io import read, write
from sella import Sella

BOHR = 0.52917721092
HARTREE_EV = 27.211386245988

ap = argparse.ArgumentParser()
ap.add_argument("guess"); ap.add_argument("out")
ap.add_argument("--charge", type=int, default=0); ap.add_argument("--mult", type=int, default=1)
ap.add_argument("--basis", default="def2-svp"); ap.add_argument("--steps", type=int, default=60)
ap.add_argument("--fmax", type=float, default=0.03); ap.add_argument("--no-solvent", action="store_true")
a = ap.parse_args()

from pyscf import gto  # noqa: E402
from gpu4pyscf import dft  # noqa: E402

state = {"dm": None, "calls": 0, "solvent": None, "log": []}


class G4P(Calculator):
    implemented_properties = ["energy", "forces"]

    def calculate(self, atoms=None, properties=("energy",), system_changes=all_changes):
        super().calculate(atoms, properties, system_changes)
        t = time.time()
        mol = gto.M(atom=[(s, p) for s, p in zip(self.atoms.get_chemical_symbols(), self.atoms.positions)],
                    basis=a.basis, charge=a.charge, spin=a.mult - 1, verbose=0)
        mf = dft.RKS(mol, xc="M062X").density_fit()
        mf.disp = "d3zero"
        mf.grids.level = 3
        if not a.no_solvent:
            try:
                mf = mf.SMD()
                mf.with_solvent.solvent = "acetonitrile"
                state["solvent"] = "SMD(acetonitrile)"
            except Exception as exc:  # noqa: BLE001
                state["solvent"] = f"gas (SMD unavailable: {exc})"
        e = mf.kernel(dm0=state["dm"])
        if not mf.converged:
            mf.max_cycle = 200
            e = mf.kernel(dm0=mf.make_rdm1())
        state["dm"] = mf.make_rdm1()
        g = mf.nuc_grad_method().kernel()
        g = g.get() if hasattr(g, "get") else np.asarray(g)
        state["calls"] += 1
        self.results = {"energy": float(e) * HARTREE_EV, "forces": -np.asarray(g) * HARTREE_EV / BOHR}
        state["log"].append({"call": state["calls"], "E": float(e), "s": round(time.time() - t, 1)})
        print(f"call {state['calls']} E {float(e):.8f} {time.time() - t:.1f}s", flush=True)


atoms = read(a.guess)
atoms.calc = G4P()
t0 = time.time()
opt = Sella(atoms, internal=True, logfile=a.out + ".sella.log", trajectory=a.out + ".traj")
conv = False
try:
    conv = opt.run(fmax=a.fmax, steps=a.steps)
except RuntimeError as exc:  # Sella internal coordinate failure -> Cartesian
    print("internal failed:", exc, "-> Cartesian", flush=True)
    opt = Sella(atoms, internal=False, logfile=a.out + ".sella.log")
    conv = opt.run(fmax=a.fmax, steps=a.steps)
write(a.out + ".xyz", atoms, comment=f"M06-2X-D3/{a.basis}/{state['solvent']} Sella TS from {a.guess}")
json.dump({"converged": bool(conv), "calls": state["calls"], "hours": (time.time() - t0) / 3600,
           "E": state["log"][-1]["E"] if state["log"] else None, "level": f"M06-2X-D3(0)/{a.basis}/{state['solvent']}",
           "log": state["log"]}, open(a.out + ".json", "w"), indent=1)
print("done", conv, state["calls"], flush=True)
