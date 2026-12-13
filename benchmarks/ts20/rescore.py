"""Single-point rescoring of stored structures with another method (energy only, no geometry change).

    python rescore.py METHOD in.jsonl out.jsonl [-j 24]      METHOD e.g. GFN2-xTB
Adds E_<METHOD> (Hartree) to every record that has an xyz; the structure is the engine's own.
"""
import argparse
import json
import os
from concurrent.futures import ProcessPoolExecutor

os.environ.setdefault("OMP_NUM_THREADS", "1")


def one(args):
    method, r = args
    if "xyz" not in r:
        return r
    from lobile.engines import tb
    from lobile.molecule import Molecule

    lines = r["xyz"].strip().split("\n")
    m = Molecule.from_xyz(f"{len(lines)}\n\n" + "\n".join(lines), charge=r["charge"], mult=r["mult"],
                          perceive=False)
    try:
        if method == "AIMNet2":
            r["E_" + method] = _aimnet2(m, r)
        else:
            r["E_" + method] = tb.singlepoint(m, method).energy
    except Exception as e:  # noqa: BLE001
        r["E_" + method + "_error"] = str(e)[:200]
    return r


AIMNET2_Z = {1, 5, 6, 7, 8, 9, 14, 15, 16, 17, 33, 34, 35, 53}
_CALC = {}


def _aimnet2(m, r):
    """AIMNet2 (wB97M-D3 trained, closed shell) single point in Hartree. A ground-state ML potential
    used here only to rank conformers of the same drawn TS against each other; the half-bond core
    is the same in every candidate, so its error is meant to cancel. Not a TS-trained model."""
    if r["mult"] != 1:
        raise ValueError("AIMNet2 model is closed-shell only")
    bad = set(int(z) for z in m.numbers) - AIMNET2_Z
    if bad:
        raise ValueError(f"elements outside AIMNet2: {sorted(bad)}")
    from ase import Atoms
    from aimnet.calculators import AIMNet2ASE

    c = r["charge"]
    if c not in _CALC:
        _CALC[c] = AIMNet2ASE("aimnet2", charge=c)
    at = Atoms(numbers=m.numbers, positions=m.coords)
    at.calc = _CALC[c]
    return float(at.get_potential_energy()) / 27.211386245988


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("method")
    ap.add_argument("inp")
    ap.add_argument("out")
    ap.add_argument("-j", type=int, default=24)
    a = ap.parse_args()
    recs = [json.loads(x) for x in open(a.inp)]
    with ProcessPoolExecutor(a.j) as ex, open(a.out, "w") as fo:
        for r in ex.map(one, [(a.method, r) for r in recs]):
            fo.write(json.dumps(r) + "\n")
