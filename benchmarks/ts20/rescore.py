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
        r["E_" + method] = tb.singlepoint(m, method).energy
    except Exception as e:  # noqa: BLE001
        r["E_" + method + "_error"] = str(e)[:200]
    return r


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
