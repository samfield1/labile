"""Diels-Alder evaluation of prior-art TS force-field methods: ReaxFF (published sets, no fitting),
EVB (MMFF94 diabats; H12 + product offset fitted on butadiene+ethylene, transferred to Cp+acrolein),
SEAM (MMFF94 diabats; offset 0 = out of the box, and offset fitted on butadiene+ethylene).
Same test as bench.py: Sella from the DFT TS with the method, FD Hessian, compare to DFT.
"""
import json
import time

import numpy as np
from ase.io import read
from scipy.optimize import minimize
from sella import Sella

from bench import fd_hessian, freqs, kabsch
from evb_calc import EVB, SeamObjective, graphs_from_ts
from reaxff_calc import ReaxFF

refs = json.load(open("refs.json"))
DA = ["DA-butadiene-ethylene", "DA-cp-acrolein-endo"]
TRAIN = "DA-butadiene-ethylene"
out = open("results_da_ff.jsonl", "w")


def score(label, method, at, x_ref, conv, steps, t0, extra=None):
    r = refs[label]
    ni, low = freqs(at, fd_hessian(at))
    d = lambda X, i, j: float(np.linalg.norm(X[i] - X[j]))
    pr = [round(d(x_ref, i, j), 3) for i, j in r["pairs"]]
    pm = [round(d(at.positions, i, j), 3) for i, j in r["pairs"]]
    res = {"ts": label, "method": method, "converged": bool(conv), "steps": steps, "nimag": ni, "lowest_cm": low,
           "pairs_ref": pr, "pairs_m": pm, "max_dpair": round(max(abs(a - b) for a, b in zip(pm, pr)), 3),
           "core_rmsd": round(kabsch(at.positions[r["core"]], x_ref[r["core"]]), 3), "s": round(time.time() - t0, 1),
           **(extra or {})}
    out.write(json.dumps(res) + "\n"); out.flush()
    print(f"{label:24} {method:28} {ni}i  pairs {pm} (DFT {pr})  core RMSD {res['core_rmsd']}", flush=True)
    return res


def saddle(label, method, calc, extra=None):
    at = read(refs[label]["xyz"]); x_ref = at.positions.copy(); t0 = time.time()
    try:
        at.calc = calc
        opt = Sella(at, internal=False, hessian_function=fd_hessian, logfile=None)
        conv = opt.run(fmax=0.01, steps=300)
        return score(label, method, at, x_ref, conv, opt.nsteps, t0, extra)
    except Exception as e:  # noqa: BLE001
        print(label, method, "ERROR", type(e).__name__, str(e)[:200], flush=True)
        out.write(json.dumps({"ts": label, "method": method, "error": str(e)[:300]}) + "\n")


graphs = {}
for lab in DA:
    at = read(refs[lab]["xyz"])
    graphs[lab] = graphs_from_ts(at.get_chemical_symbols(), at.positions, refs[lab]["pairs"])

print("== ReaxFF, published parameter sets, no fitting")
for ff in ["cho", "lg", "budzien", "rdx", "mattsson"]:
    for lab in DA:
        saddle(lab, f"ReaxFF ({ff})", ReaxFF(f"reaxff/ffield.reax.{ff}"))

print("== EVB (MMFF94 diabats): fit H12, dE_P on", TRAIN, "so the DFT TS is a stationary point")
at = read(refs[TRAIN]["xyz"]); mr, mp = graphs[TRAIN]


def force_norm(p):
    h12, dep = abs(p[0]) + 1e-3, p[1]
    at.calc = EVB(mr, mp, h12=h12, de_p=dep)
    return float(np.linalg.norm(at.get_forces()))


t_fit = time.time()
best = min((minimize(force_norm, x0, method="Nelder-Mead", options={"maxiter": 400, "xatol": 1e-4, "fatol": 1e-5})
            for x0 in ([0.5, -9.0], [1.5, -9.0], [3.0, -8.0], [0.5, 0.0])), key=lambda r: r.fun)
H12, DEP = abs(best.x[0]) + 1e-3, best.x[1]
t_fit = time.time() - t_fit
print(f"fitted H12 {H12:.3f} eV, dE_P {DEP:.3f} eV, |F| at DFT TS {best.fun:.3f} eV/A  (fit {t_fit:.1f} s)", flush=True)
out.write(json.dumps({"ts": TRAIN, "method": "EVB fit step", "s": round(t_fit, 1), "h12": H12, "de_p": DEP}) + "\n")
for lab in DA:
    tag = "fit" if lab == TRAIN else "transfer"
    saddle(lab, f"EVB ({tag})", EVB(*graphs[lab], h12=H12, de_p=DEP), {"h12": H12, "de_p": DEP})

print("== SEAM (MMFF94 diabats): minimum of the crossing seam")


def seam(lab, dep):
    r = refs[lab]; at = read(r["xyz"]); x_ref = at.positions.copy(); t0 = time.time()
    obj = SeamObjective(*graphs[lab], de_p=dep, k=50.0)
    res = minimize(lambda v: obj(v.reshape(-1, 3))[:2], x_ref.ravel(), jac=True, method="L-BFGS-B", options={"maxiter": 5000})
    x = res.x.reshape(-1, 3)
    d = lambda X, i, j: float(np.linalg.norm(X[i] - X[j]))
    pr = [round(d(x_ref, i, j), 3) for i, j in r["pairs"]]
    pm = [round(d(x, i, j), 3) for i, j in r["pairs"]]
    return {"converged": bool(res.success), "pairs_ref": pr, "pairs_m": pm,
            "max_dpair": round(max(abs(a - b) for a, b in zip(pm, pr)), 3),
            "core_rmsd": round(kabsch(x[r["core"]], x_ref[r["core"]]), 3), "s": round(time.time() - t0, 1),
            "nimag": None, "note": "SEAM point (constrained minimum); no Hessian test"}


for lab in DA:
    rr = {"ts": lab, "method": "SEAM (offset 0)", **seam(lab, 0.0)}
    out.write(json.dumps(rr) + "\n"); print(f"{lab:24} SEAM (offset 0)              pairs {rr['pairs_m']} (DFT {rr['pairs_ref']})  core RMSD {rr['core_rmsd']}", flush=True)
t_fit = time.time()
scan = [(dep, seam(TRAIN, dep)["max_dpair"]) for dep in np.arange(-12.0, 4.01, 0.5)]
c = min(scan, key=lambda t: t[1])[0]
fine = [(dep, seam(TRAIN, dep)["max_dpair"]) for dep in np.arange(c - 0.5, c + 0.51, 0.1)]
SDEP = float(min(fine, key=lambda t: t[1])[0]); t_fit = time.time() - t_fit
print("SEAM offset scan (eV, max dpair):", [(round(a, 1), b) for a, b in scan], flush=True)
print(f"SEAM fitted offset {SDEP:.2f} eV on {TRAIN} (fit {t_fit:.1f} s)", flush=True)
out.write(json.dumps({"ts": TRAIN, "method": "SEAM fit step", "s": round(t_fit, 1), "de_p": SDEP}) + "\n")
for lab in DA:
    tag = "fit" if lab == TRAIN else "transfer"
    rr = {"ts": lab, "method": f"SEAM ({tag} offset)", "de_p": SDEP, **seam(lab, SDEP)}
    out.write(json.dumps(rr) + "\n"); print(f"{lab:24} SEAM ({tag} offset)        pairs {rr['pairs_m']} (DFT {rr['pairs_ref']})  core RMSD {rr['core_rmsd']}", flush=True)
