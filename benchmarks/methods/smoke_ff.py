"""Setup smoke test (no benchmarking): each TS method gives an energy and forces that match finite
differences; SEAM finds a seam point. Systems: DFT TSs from ~/claude-jobs/tsbench/refs."""
import json
import numpy as np
from ase.io import read
from scipy.optimize import minimize
from rdkit import Chem

from reaxff_calc import ReaxFF
from evb_calc import EVB, SeamObjective, graphs_from_ts

refs = json.load(open("refs.json"))


def fd_check(at, n=4, h=1e-4):
    f = at.get_forces()
    rng = np.random.default_rng(0)
    err = []
    for _ in range(n):
        i, k = rng.integers(len(at)), rng.integers(3)
        x0 = at.positions.copy()
        at.positions[i, k] += h; ep = at.get_potential_energy()
        at.positions = x0.copy(); at.positions[i, k] -= h; em = at.get_potential_energy()
        at.positions = x0
        err.append(abs(-(ep - em) / (2 * h) - f[i, k]))
    return max(err), float(np.abs(f).max())


print("== ReaxFF (LAMMPS REAXFF/QEq)")
for label, ff in [("DA-butadiene-ethylene", "ffield.reax.cho"), ("DA-butadiene-ethylene", "ffield.reax.lg"),
                  ("TS11", "ffield.reax.lg"), ("TS11", "ffield.reax.rdx")]:
    at = read(refs[label]["xyz"]); at.calc = ReaxFF("reaxff/" + ff)
    e = at.get_potential_energy(); fe, fmax = fd_check(at)
    print(f"{label:24} {ff:20} E {e:10.3f} eV  |F|max {fmax:6.2f}  FD err {fe:.1e}", flush=True)

print("== EVB / SEAM (MMFF94 diabats)")
for label in ["DA-butadiene-ethylene", "DA-cp-acrolein-endo"]:
    r = refs[label]; at = read(r["xyz"])
    mr, mp = graphs_from_ts(at.get_chemical_symbols(), at.positions, r["pairs"])
    print(label, "reactant", Chem.MolToSmiles(Chem.RemoveHs(mr)), "product", Chem.MolToSmiles(Chem.RemoveHs(mp)))
    at.calc = EVB(mr, mp, h12=0.5)
    e = at.get_potential_energy(); fe, fmax = fd_check(at)
    er, ep = at.calc.results["diabats"]
    print(f"  EVB  E {e:8.3f} eV  diabats R {er:.3f} P {ep:.3f}  |F|max {fmax:.2f}  FD err {fe:.1e}")
    obj = SeamObjective(mr, mp)
    res = minimize(lambda v: obj(v.reshape(-1, 3))[:2], at.positions.ravel(), jac=True, method="L-BFGS-B",
                   options={"maxiter": 2000})
    x = res.x.reshape(-1, 3)
    d = [round(float(np.linalg.norm(x[i] - x[j])), 3) for i, j in r["pairs"]]
    dref = [round(float(np.linalg.norm(at.positions[i] - at.positions[j])), 3) for i, j in r["pairs"]]
    print(f"  SEAM converged={res.success} |E_R-E_P|={abs(obj(x)[2]):.3f} eV  pairs {d} (DFT {dref})", flush=True)
