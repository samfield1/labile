"""Measurement 3: does Sella (GFN1, unrestrained) from the button's structure reach the DFT saddle?

    python basin.py refs.json results/M4.jsonl out.jsonl [-j 48]
hit = exactly 1 imaginary mode, every half bond within 0.20 A of DFT, core RMSD <= 0.30 A
(prepbench's criterion).
"""
import argparse
import json
import os
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np  # noqa: E402

from textbook import kabsch, ref_molecule  # noqa: E402


def one(args):
    r, ref, base = args
    from lobile import tsclean

    out = {"ts": r["ts"], "engine": r["engine"]}
    t0 = time.time()
    try:
        m = ref_molecule(ref, base)
        x_ref = m.coords.copy()
        lines = r["xyz"].strip().split("\n")
        m.coords = np.array([[float(v) for v in ln.split()[1:]] for ln in lines])
        res = tsclean.sella_ts(m, method="GFN1-xTB")
        f = tsclean.frequencies(res.mol, method="GFN1-xTB")
        x = res.mol.coords
        dp = max(abs(np.linalg.norm(x[i] - x[j]) - np.linalg.norm(x_ref[i] - x_ref[j])) for i, j in ref["pairs"])
        core = kabsch(x[ref["core"]], x_ref[ref["core"]])
        out.update({"nimag": int(f.n_imaginary), "max_dpair": round(float(dp), 3), "core_rmsd": round(float(core), 3),
                    "converged": bool(res.converged),
                    "hit": bool(f.n_imaginary == 1 and dp <= 0.20 and core <= 0.30)})
    except Exception as e:  # noqa: BLE001
        out["error"] = f"{type(e).__name__}: {e}"[:200]
        out["hit"] = False
    out["s"] = round(time.time() - t0, 1)
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("refs")
    ap.add_argument("inp")
    ap.add_argument("out")
    ap.add_argument("-j", type=int, default=48)
    a = ap.parse_args()
    base = Path(a.refs).resolve().parent
    refs = json.load(open(a.refs))
    recs = [json.loads(x) for x in open(a.inp)]
    recs = [r for r in recs if "xyz" in r and refs.get(r["ts"], {}).get("pairs")]
    with ProcessPoolExecutor(a.j) as ex, open(a.out, "w") as fo:
        for fu in as_completed([ex.submit(one, (r, refs[r["ts"]], base)) for r in recs]):
            o = fu.result()
            fo.write(json.dumps(o) + "\n")
            fo.flush()
