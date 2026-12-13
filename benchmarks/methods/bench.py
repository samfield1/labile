"""Does method M have a saddle where DFT has one? Sella (Cartesian, finite-difference initial
Hessian) started AT the reference DFT TS with M; FD Hessian at the end -> imaginary count.
Scored against the DFT TS: forming/breaking pair distances and reaction-centre RMSD. Gas phase.

    python bench.py refs.json METHOD out.jsonl [-j 16]
"""
import argparse
import json
import os
import time
import traceback
from concurrent.futures import ProcessPoolExecutor, as_completed

os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np  # noqa: E402


def fd_hessian(atoms, h=0.005):
    x0 = atoms.positions.copy()
    n = len(atoms)
    H = np.zeros((3 * n, 3 * n))
    for k in range(3 * n):
        for s in (1, -1):
            x = x0.copy(); x.flat[k] += s * h
            atoms.positions = x
            H[k] -= s * atoms.get_forces().ravel() / (2 * h)
    atoms.positions = x0
    return 0.5 * (H + H.T)


def freqs(atoms, H):
    m = np.repeat(atoms.get_masses(), 3)
    Hm = H / np.sqrt(np.outer(m, m))
    x = atoms.positions - atoms.get_center_of_mass()
    sm = np.sqrt(atoms.get_masses())
    vecs = []
    for k in range(3):
        v = np.zeros_like(x); v[:, k] = 1; vecs.append((v * sm[:, None]).ravel())
        e = np.zeros(3); e[k] = 1; vecs.append((np.cross(e, x) * sm[:, None]).ravel())
    Q, _ = np.linalg.qr(np.array(vecs).T)
    P = np.eye(len(m)) - Q @ Q.T
    w = np.linalg.eigvalsh(P @ Hm @ P)
    cm = sorted(np.sign(w) * np.sqrt(np.abs(w)) * 521.47)  # sqrt(eV/A^2/amu) -> cm^-1
    return int(sum(1 for c in cm if c < -50)), [round(float(c)) for c in cm[:3]]


def kabsch(a, b):
    pa, pb = a - a.mean(0), b - b.mean(0)
    u, _, vt = np.linalg.svd(pa.T @ pb)
    r = u @ np.diag([1, 1, np.sign(np.linalg.det(u @ vt))]) @ vt
    return float(np.sqrt(((pa @ r - pb) ** 2).sum(1).mean()))


def run(label, ref, method):
    import methods as M
    from ase.io import read
    from sella import Sella
    torch_threads()
    t0 = time.time()
    out = {"ts": label, "method": method, "step": ref.get("step")}
    try:
        at = read(ref["xyz"])
        if method in M.ELEMENTS and not set(at.numbers.tolist()) <= M.ELEMENTS[method]:
            out["skip"] = "elements"; return out
        x_ref = at.positions.copy()
        at.calc = M.get(method, ref.get("charge", 0))
        opt = Sella(at, internal=False, hessian_function=fd_hessian, logfile=None)
        conv = opt.run(fmax=0.01, steps=300)
        ni, low = freqs(at, fd_hessian(at))
        d = lambda X, i, j: float(np.linalg.norm(X[i] - X[j]))
        pr = [round(d(x_ref, i, j), 3) for i, j in ref["pairs"]]
        pm = [round(d(at.positions, i, j), 3) for i, j in ref["pairs"]]
        out.update({"converged": bool(conv), "steps": opt.nsteps, "nimag": ni, "lowest_cm": low,
                    "pairs_ref": pr, "pairs_m": pm,
                    "max_dpair": round(max(abs(a - b) for a, b in zip(pm, pr)), 3),
                    "core_rmsd": round(kabsch(at.positions[ref["core"]], x_ref[ref["core"]]), 3),
                    "heavy_rmsd": round(kabsch(at.positions[at.numbers > 1], x_ref[at.numbers > 1]), 3),
                    "xyz": "".join(f"{s} {p[0]:.5f} {p[1]:.5f} {p[2]:.5f}\n"
                                   for s, p in zip(at.get_chemical_symbols(), at.positions))})
    except Exception as e:  # noqa: BLE001
        out["error"] = f"{type(e).__name__}: {e}"[:300]; out["trace"] = traceback.format_exc()[-800:]
    out["s"] = round(time.time() - t0, 1)
    return out


def torch_threads():
    try:
        import torch; torch.set_num_threads(1)
    except ImportError:
        pass


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("refs"); ap.add_argument("method"); ap.add_argument("out")
    ap.add_argument("-j", type=int, default=16)
    a = ap.parse_args()
    refs = json.load(open(a.refs))
    done = {r["ts"] for r in map(json.loads, open(a.out))} if os.path.exists(a.out) else set()
    with ProcessPoolExecutor(a.j) as ex, open(a.out, "a") as f:
        futs = [ex.submit(run, k, v, a.method) for k, v in refs.items() if k not in done]
        for fu in as_completed(futs):
            r = fu.result(); f.write(json.dumps(r) + "\n"); f.flush()
            print(r["ts"], r.get("nimag"), r.get("max_dpair"), r.get("core_rmsd"), r.get("skip") or r.get("error", "")[:100], r.get("s"), flush=True)
