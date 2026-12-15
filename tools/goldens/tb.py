"""Goldens for engine/tblite.ts, optimizer.ts and gfnts.ts.

Run: uv run python tools/goldens/tb.py  (from the repo root; needs the labile reference code).
Writes tests/goldens/tb/sp_<case>_<method>[_<solvent>].json (one per single point, full precision)
and tests/goldens/tb/gfnts_<case>.json.

Single points: every case in cases.json at GFN1-xTB and GFN2-xTB, plus GFN2-xTB/ALPB(water) for
formamide and methylammonium. Each file carries what engines.tb.TBResult carries (method, energy,
gradient (n,3), charges, wbo (n,n), orbital energies, occupations, coefficients (nao, size of the
orbital-energy vector) as the reference reshapes them, dipole, homo), the dict TBResult.summary()
returns, and bond_orders(0.1). gfnts: the reference server._run_job('gfnts') result dict plus the
frame trace (every frame's step/energy/restraint/fmax; coordinates only for the first and last).
"""
import json
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
from cases import ROOT, load  # noqa: E402

from labile import server  # noqa: E402
from labile.engines import tb  # noqa: E402
from labile.molecule import Molecule  # noqa: E402

OUT = ROOT / "tests" / "goldens" / "tb"


def sp(name: str, d: dict, method: str, solvent: str | None) -> dict:
    m = Molecule.from_json(d)
    t = tb.TB(m.numbers, charge=m.charge, uhf=m.uhf, method=method, solvent=solvent)
    r = t.compute(m.coords)
    return {
        "case": name, "method": r.method, "solvent": solvent, "charge": m.charge, "uhf": m.uhf,
        "energy": r.energy, "gradient": r.gradient.tolist(), "charges": r.charges.tolist(),
        "wbo": r.wbo.tolist(), "orbital_energies": r.orbital_energies.tolist(),
        "occupations": r.occupations.tolist(), "coefficients": r.coefficients.tolist(),
        "dipole": r.dipole.tolist(), "homo": r.homo, "summary": r.summary(),
        "bond_orders_0p1": [[i, j, v] for (i, j), v in r.bond_orders(0.1).items()],
    }


def ipea1(name: str, d: dict) -> dict:
    """IPEA1-xTB energy/gradient/charges straight from tblite (the reference TB wrapper's
    basis.use() has no IPEA1 table, so engines.tb.TB cannot run it; the numbers are the same C
    library either way)."""
    from labile.elements import ANGSTROM_TO_BOHR
    from tblite.interface import Calculator

    m = Molecule.from_json(d)
    c = Calculator("IPEA1-xTB", m.numbers, m.coords * ANGSTROM_TO_BOHR, charge=float(m.charge), uhf=m.uhf)
    c.set("verbosity", 0)
    r = c.singlepoint()
    return {"case": name, "method": "IPEA1-xTB", "energy": float(r.get("energy")),
            "gradient": np.array(r.get("gradient")).tolist(), "charges": np.array(r.get("charges")).tolist()}


def hot(name: str, d: dict, method: str) -> dict:
    """The smeared rescue calculator of tb.TB._fresh (max-iter 1000, kT 0.005 Eh) run directly:
    the SCF rarely fails on real inputs, so this is how the rescue settings are tested."""
    t = tb.TB(Molecule.from_json(d).numbers, charge=d["charge"], uhf=d["mult"] - 1, method=method)
    m = Molecule.from_json(d)
    c = t._make(m.coords * 1.0 / 0.52917721092)
    c.set("max-iter", 1000)
    c.set("temperature", 0.005)
    r = c.singlepoint()
    return {"case": name, "method": method, "energy": float(r.get("energy")),
            "gradient": np.array(r.get("gradient")).tolist()}


def perturbed(d: dict, seed: int, sigma: float) -> dict:
    """Deterministic random displacement of every atom (A), so the relax has real work to do."""
    rng = np.random.default_rng(seed)
    out = json.loads(json.dumps(d))
    for a in out["atoms"]:
        for k in "xyz":
            a[k] = a[k] + float(rng.normal(0.0, sigma))
    return out


def gfnts(name: str, d: dict, restraints=None) -> dict:
    frames = []
    tb._CACHE.clear()  # every job starts from a cold calculator, as the TS port does

    def emit(msg):
        if msg.get("type") == "frame":
            frames.append(msg)

    t0 = time.time()
    res = server._run_job("gfnts", {"molecule": d, "solvent": None, **({"restraints": restraints} if restraints else {})}, emit)
    sec = time.time() - t0
    slim = [{k: f[k] for k in ("step", "energy_hartree", "restraint_ev", "fmax", "method")} for f in frames]
    return {"case": name, "result": res, "n_frames": len(frames), "frames": slim,
            "first_coords": frames[0]["coords"], "last_coords": frames[-1]["coords"],
            "reference_seconds": sec, "molecule": d, "restraints": restraints or []}


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    cases = load()
    jobs = [(n, d, m, None) for n, d in cases.items() for m in ("GFN1-xTB", "GFN2-xTB")]
    jobs += [(n, cases[n], "GFN2-xTB", "water") for n in ("formamide", "methylammonium")]
    for n, d, m, s in jobs:
        out = sp(n, d, m, s)
        f = OUT / f"sp_{n}_{m.split('-')[0].lower()}{'_' + s if s else ''}.json"
        f.write_text(json.dumps(out))
        print(f.name, f"{f.stat().st_size / 1e3:.0f} kB", out["energy"])
    for n in ("water", "formamide"):
        (OUT / f"sp_{n}_ipea1.json").write_text(json.dumps(ipea1(n, cases[n])))
    for n in ("formamide", "da_endo_ts", "allyl"):
        (OUT / f"hot_{n}_gfn1.json").write_text(json.dumps(hot(n, cases[n], "GFN1-xTB")))
    # the bundled TSs are already relaxed (1 step), so the real tests are displaced copies
    user = [{"kind": "distance", "atoms": [0, 5], "target": 3.0, "k": 5.0},
            {"kind": "angle", "atoms": [1, 0, 5], "target": 100.0, "k": 5.0},
            {"kind": "dihedral", "atoms": [1, 0, 5, 6], "target": 30.0, "k": 5.0}]
    runs = [("da_endo_ts", cases["da_endo_ts"], None),
            ("michael_ts", cases["michael_ts"], None),
            ("da_endo_ts_pert", perturbed(cases["da_endo_ts"], 7, 0.10), None),
            ("michael_ts_pert", perturbed(cases["michael_ts"], 11, 0.08), None),
            ("da_endo_ts_pert_restr", perturbed(cases["da_endo_ts"], 7, 0.10), user)]
    for n, d, rs in runs:
        out = gfnts(n, d, rs)
        f = OUT / f"gfnts_{n}.json"
        f.write_text(json.dumps(out))
        r = out["result"]
        print(f.name, f"{f.stat().st_size / 1e3:.0f} kB", out["n_frames"], r["steps"], r["calls"],
              r["converged"], r["energy_hartree"], out["reference_seconds"])


if __name__ == "__main__":
    main()
