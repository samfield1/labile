"""Automatic TS-preparation benchmark: does lobile get from a *drawing* to the DFT saddle?

For each reference DFT TS the script plays the user:
  1. DRAW. Topology from GFN1 Wiberg orders at the reference, rounded to what a chemist draws
     (1, 1.5, 2, 3); every forming/breaking pair set to 0.5. Fresh 3D coordinates from
     distance-bounds embedding (`lobile.embed.ts_conformers`); R/S and E/Z of the non-partial
     graph are read off the reference, nothing else is.
       variant "auto": the first embedded conformer (what you get with no further input)
       variant "face": of 12 embeddings, the one whose reaction centre best matches the
                       reference (stands in for a user who draws the right face, endo/exo,
                       chair/boat). An upper-ish bound, labelled as such.
  2. PREPARE + REFINE with lobile's own functions, GFN1-xTB throughout:
       embed_sella  drawing -> Sella
       qc_sella     drawing -> quick_clean (Pauling-restrained relax) -> Sella
       guided       drawing -> tsclean.guided_ts (the one-button route)
       auto_ts      drawing -> tsclean.auto_ts (assemble, clean, scan, Sella)
     Basin test, no drawing: DFT TS + Gaussian noise of RMS s per Cartesian coordinate
       perturb<s>   -> Sella
  3. SCORE against DFT: imaginary count (GFN1 FD Hessian), max |d| over forming/breaking pairs,
     reaction-centre Kabsch RMSD (reflection allowed; wrong faces are diastereomeric and still show up). hit = 1 imaginary,
     pairs within 0.20 A, core RMSD <= 0.30 A.

    python prepbench.py refs.json PIPELINE VARIANT out.jsonl [-j 16]
"""
import argparse
import json
import os
import time
import traceback
from concurrent.futures import ProcessPoolExecutor, as_completed

os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np  # noqa: E402

METHOD = "GFN1-xTB"


def kabsch(a, b):
    """Best-fit RMSD allowing reflection: a labelled mirror image of the same TS is the same TS
    (no chiral environment here). Endo/exo, chair/boat and wrong faces are diastereomeric, not
    mirror images, so they still score badly."""
    pa, pb = a - a.mean(0), b - b.mean(0)
    best = np.inf
    for m in (np.eye(3), np.diag([1.0, 1.0, -1.0])):
        q = pa @ m
        u, _, vt = np.linalg.svd(q.T @ pb)
        r = u @ np.diag([1, 1, np.sign(np.linalg.det(u @ vt))]) @ vt
        best = min(best, float(np.sqrt(((q @ r - pb) ** 2).sum(1).mean())))
    return best


def drawn_order(w):
    if w < 0.6:
        return None
    if w < 1.3:
        return 1.0
    if w < 1.7:
        return 1.5
    if w < 2.4:
        return 2.0
    return 3.0


def draw(ref):
    """Reference molecule carrying user-style bonds. Coordinates are still the reference's and are
    only used for stereo perception and the 'face' selection."""
    from lobile.engines import tb
    from lobile.molecule import Molecule

    m = Molecule.from_xyz(open(ref["xyz"]).read(), charge=int(ref.get("charge", 0)),
                          mult=int(ref.get("mult", 1)), perceive=False)
    r = tb.singlepoint(m, METHOD)
    bonds = {}
    for (i, j), w in r.bond_orders(0.3).items():
        o = drawn_order(w)
        if o:
            bonds[(i, j)] = o
    for i, j in ref["pairs"]:
        bonds[(min(i, j), max(i, j))] = 0.5
    m.bonds = bonds
    return m


def drawing_coords(m, ref, variant, seed):
    from lobile.embed import ts_conformers
    from lobile.tsclean import pauling_distance

    targets = {(i, j): pauling_distance(int(m.numbers[i]), int(m.numbers[j]), 0.5)
               for i, j in (tuple(sorted(p)) for p in ref["pairs"])}
    confs = ts_conformers(m, targets, n=1 if variant == "auto" else 12, seed=seed)
    if not confs:
        raise RuntimeError("embedding produced no conformer")
    if variant == "auto":
        return confs[0]
    core = ref["core"]
    return min(confs, key=lambda x: kabsch(x[core], m.coords[core]))


def run(label, ref, pipeline, variant):
    from lobile import tsclean

    t0 = time.time()
    out = {"ts": label, "pipeline": pipeline, "variant": variant, "method": METHOD,
           "charge": int(ref.get("charge", 0)), "mult": int(ref.get("mult", 1)), "step": ref.get("step")}
    try:
        m = draw(ref)
        x_ref = m.coords.copy()
        seed = 0xC0FFEE
        if pipeline.startswith("perturb"):
            s = float(pipeline[len("perturb"):])
            start = m.copy()
            start.coords = x_ref + np.random.default_rng(seed).normal(0, s, x_ref.shape)
            res = tsclean.sella_ts(start, method=METHOD)
        else:
            start = m.copy()
            start.coords = drawing_coords(m, ref, variant, seed)
            out["draw_core_rmsd"] = round(kabsch(start.coords[ref["core"]], x_ref[ref["core"]]), 3)
            if pipeline == "embed_sella":
                res = tsclean.sella_ts(start, method=METHOD)
            elif pipeline == "qc_sella":
                cl = tsclean.quick_clean(start, method=METHOD)
                res = tsclean.sella_ts(cl.mol, method=METHOD)
            elif pipeline == "guided":
                res = tsclean.guided_ts(start, method=METHOD)
            elif pipeline == "auto_ts":
                res = tsclean.auto_ts(start, method=METHOD)
            else:
                raise ValueError(pipeline)
        x = res.mol.coords
        f = tsclean.frequencies(res.mol, method=METHOD)
        d = lambda X, i, j: float(np.linalg.norm(X[i] - X[j]))  # noqa: E731
        pr = [round(d(x_ref, i, j), 3) for i, j in ref["pairs"]]
        pm = [round(d(x, i, j), 3) for i, j in ref["pairs"]]
        dp = round(max(abs(a - b) for a, b in zip(pm, pr)), 3)
        core = round(kabsch(x[ref["core"]], x_ref[ref["core"]]), 3)
        out.update({"converged": bool(res.converged), "nimag": f.n_imaginary,
                    "lowest_cm": [round(float(v)) for v in sorted(f.wavenumbers)[:2]],
                    "pairs_ref": pr, "pairs_m": pm, "max_dpair": dp, "core_rmsd": core,
                    "hit": f.n_imaginary == 1 and dp <= 0.20 and core <= 0.30,
                    "note": (res.note or "")[:400],
                    "xyz": "".join(f"{s_} {p[0]:.5f} {p[1]:.5f} {p[2]:.5f}\n"
                                   for s_, p in zip(res.mol.symbols, x))})
    except Exception as e:  # noqa: BLE001
        out["error"] = f"{type(e).__name__}: {e}"[:300]
        out["trace"] = traceback.format_exc()[-800:]
        out["hit"] = False
    out["s"] = round(time.time() - t0, 1)
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("refs"); ap.add_argument("pipeline"); ap.add_argument("variant"); ap.add_argument("out")
    ap.add_argument("-j", type=int, default=16)
    ap.add_argument("--only", default="")
    a = ap.parse_args()
    refs = json.load(open(a.refs))
    if a.only:
        refs = {k: v for k, v in refs.items() if k in a.only.split(",")}
    done = {r["ts"] for r in map(json.loads, open(a.out))} if os.path.exists(a.out) else set()
    with ProcessPoolExecutor(a.j) as ex, open(a.out, "a") as fo:
        futs = [ex.submit(run, k, v, a.pipeline, a.variant) for k, v in refs.items() if k not in done]
        for fu in as_completed(futs):
            r = fu.result()
            fo.write(json.dumps(r) + "\n"); fo.flush()
            print(r["ts"], a.pipeline, a.variant, "hit" if r["hit"] else "miss", r.get("nimag"),
                  r.get("max_dpair"), r.get("core_rmsd"), r.get("error", "")[:120], r.get("s"), flush=True)
