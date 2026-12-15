"""Build app/src/data/uff.json: UFF atomic parameters (r1, GMP Xi) plus the half-bond Pauling
scaling lambda_ts fitted on the ts20 DFT transition states.

    python3 tools/bondlength/fit.py <path to RDKit Code/ForceField/UFF/Params.cpp>

Bond length (engine/bondlength.ts), UFF's own formula with one extra constant:
    r(n) = R (1 - lam ln n) - rEN,   R = r1_i + r1_j,
    rEN  = r1_i r1_j (sqrt Xi - sqrt Xj)^2 / (Xi r1_i + Xj r1_j)   (O'Keefe-Breese)
    lam  = 0.1332 for n >= 1 (UFF, Rappe et al. JACS 1992), lam_ts for n < 1 (fitted here).

Fit data: calib-ts20.json, the per-element-pair MEDIAN DFT lengths of drawn half bonds over the
ts20 training papers (82 bonds; desktop:benchmarks/ts20/calib.json, ratio x Pyykko radii sum).
The per-bond geometries (data/ts20/refs) are no longer on disk, so this fits pair medians, each
weighted by its count. Typing assumed at the forming bond: C_2, N_2, B_2, H_, Br, I_ (sp2 ends,
as in the cycloadditions and additions that dominate the set). lam_ts is the weighted median of
the per-pair lam values. A calibrated pair uses its own lam (lambda_pair); every other pair uses
lam_ts. Pairs absent from the set (C-O, O-H, every metal) are extrapolation.
"""
import json
import math
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE.parents[1] / "app" / "src" / "data" / "uff.json"
PYYKKO = {"H": 0.32, "B": 0.85, "C": 0.75, "N": 0.71, "Br": 1.14, "I": 1.33}
FIT_TYPE = {"H": "H_", "B": "B_2", "C": "C_2", "N": "N_2", "Br": "Br", "I": "I_"}
LAMBDA = 0.1332


def parse(params_cpp):
    src = Path(params_cpp).read_text()
    body = src[src.index("defaultParamData ="):]
    body = body[:body.index(";")]
    text = "".join(re.findall(r'"((?:[^"\\]|\\.)*)"', body)).replace("\\n", "\n").replace("\\t", "\t")
    types = {}
    for line in text.split("\n"):
        f = line.split()
        if not f or f[0].startswith("#"):
            continue
        types[f[0]] = [float(f[1]), float(f[9])]  # r1, GMP Xi (columns: Atom r1 theta0 x1 D1 zeta Z1 Vi Uj Xi Hard Radius)
    return types


def r_en(a, b):
    (ri, xi), (rj, xj) = a, b
    return ri * rj * (math.sqrt(xi) - math.sqrt(xj)) ** 2 / (xi * ri + xj * rj)


def main(params_cpp):
    types = parse(params_cpp)
    calib = json.loads((HERE / "calib-ts20.json").read_text())
    rows = []
    for pair, ratio in calib["ratio"].items():
        ea, eb = pair.split("-")
        ta, tb = types[FIT_TYPE[ea]], types[FIT_TYPE[eb]]
        d = ratio * (PYYKKO[ea] + PYYKKO[eb])
        R = ta[0] + tb[0]
        lam = (1 - (d + r_en(ta, tb)) / R) / math.log(0.5)
        rows.append((lam, calib["n"][pair], pair, d))
    rows.sort()
    total = sum(n for _, n, _, _ in rows)
    acc = 0
    for lam, n, _, _ in rows:
        acc += n
        if acc >= total / 2:
            lam_ts = lam
            break
    for lam, n, pair, d in rows:
        print(f"{pair:6s} n={n:3d} median DFT {d:.3f} A  lambda {lam:.4f}")
    print(f"lambda_ts (count-weighted median) = {lam_ts:.4f}")
    out = {
        "source": "UFF (Rappe et al., JACS 1992, 114, 10024) as tabulated in RDKit Release_2026_09_3 "
                  "Code/ForceField/UFF/Params.cpp; [r1 (A), GMP Xi]",
        "lambda": LAMBDA,
        "lambda_ts": round(lam_ts, 4),
        "lambda_ts_note": "fitted by tools/bondlength/fit.py on ts20 training pair medians (82 bonds)",
        "lambda_pair": {pair: round(lam, 4) for lam, _, pair, _ in rows},
        "types": types,
    }
    OUT.write_text(json.dumps(out, separators=(",", ":")))
    print(f"wrote {OUT} ({len(types)} types)")


if __name__ == "__main__":
    main(sys.argv[1])
