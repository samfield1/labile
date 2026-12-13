"""Fit the drawn-half-bond -> TS length map on the TRAINING papers only.

target(i, j) = s[pair] * (rcov_i + rcov_j); s = median DFT ratio over training pairs of that element
pair (>= 2 examples), else the pooled median of all non-C-C training pairs.
Split is by paper and was fixed before any engine result was seen (docs/NIGHT-LOG.md 22:25).

    python calibrate.py all/refs.json calib.json
"""
import json
import sys
from pathlib import Path

import numpy as np

TEST = ["04-leptosphin", "06-cyclolignans", "08-pseudolaric", "14-spiroaspertrione", "16-acaulone",
        "02-daphnepapytone"]
RC = {"H": 0.32, "B": 0.85, "C": 0.75, "N": 0.71, "O": 0.63, "F": 0.64, "Si": 1.16, "P": 1.11,
      "S": 1.03, "Cl": 0.99, "Br": 1.14, "I": 1.33}


def main(refs_path, out):
    refs = json.loads(Path(refs_path).read_text())
    base = Path(refs_path).parent
    by = {}
    for v in refs.values():
        if v.get("paper") in TEST:
            continue
        lines = (base / v["xyz"]).read_text().split("\n")
        n = int(lines[0])
        at = [ln.split() for ln in lines[2:2 + n]]
        el = [a[0] for a in at]
        x = np.array([[float(q) for q in a[1:4]] for a in at])
        for i, j in v["pairs"]:
            key = "-".join(sorted((el[i], el[j])))
            by.setdefault(key, []).append(float(np.linalg.norm(x[i] - x[j])) / (RC[el[i]] + RC[el[j]]))
    pooled = float(np.median([r for k, rs in by.items() if k != "C-C" for r in rs]))
    s = {k: round(float(np.median(rs)), 4) for k, rs in by.items() if len(rs) >= 2}
    res = {"ratio": s, "default_ratio": round(pooled, 4), "n": {k: len(v) for k, v in by.items()},
           "test_papers": TEST, "note": "target = ratio * (rcov_i + rcov_j); fitted on training papers"}
    Path(out).write_text(json.dumps(res, indent=1))
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main(*sys.argv[1:])
