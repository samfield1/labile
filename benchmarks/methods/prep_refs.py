"""Build refs.json from reference TS xyz files: forming/breaking pairs from GFN2 Wiberg orders
(same rule as benchmarks/boger.py partial_pairs) plus reaction-centre heavy atoms.

    python prep_refs.py refs/ refs.json   (refs/<label>.xyz; optional refs/<label>.pairs = "i j;k l")
"""
import json
import sys
from pathlib import Path

import numpy as np
from ase.data import covalent_radii
from ase.io import read
from tblite.interface import Calculator

STEP = {"TS1": "N-attack", "TS10": "N-attack", "TS-S7": "N-attack", "TS-S9": "N-attack",
        "TS2": "ring closure", "TS11": "ring closure", "TS-S8": "ring closure", "TS-S10": "ring closure",
        "TS3": "retro-DA N2 loss", "TS12": "retro-DA N2 loss", "TS4": "N2 loss (open)", "TS13": "N2 loss (open)",
        **{f"TS-S{k}": "N2 loss (open)" for k in range(1, 7)}, "TS5": "proton transfer", "TS14": "proton transfer",
        "TS6": "6pi electrocyclization", "TS15": "6pi electrocyclization", "TS16": "6pi electrocyclization",
        "DA-butadiene-ethylene": "Diels-Alder (sync)", "DA-cp-acrolein-endo": "Diels-Alder (async)",
        "Beckmann-OSOCl": "Beckmann (SOCl2-activated oxime)"}

src, dst = Path(sys.argv[1]), sys.argv[2]
out = {}
for f in sorted(src.glob("*.xyz")):
    at = read(f)
    c = Calculator("GFN2-xTB", at.numbers, at.positions / 0.52917721092)
    c.set("verbosity", 0)
    w = c.singlepoint().get("bond-orders")
    n, x = len(at), at.positions
    rc = covalent_radii[at.numbers]
    pf = f.with_suffix(".pairs")
    if pf.exists():
        pairs = [tuple(int(v) for v in p.split()) for p in pf.read_text().strip().split(";")]
    else:
        pairs = []
        for i in range(n):
            for j in range(i + 1, n):
                if not 0.15 <= w[i, j] <= 0.85:
                    continue
                d = float(np.linalg.norm(x[i] - x[j]))
                if d > 2.6 or not (d > 1.12 * (rc[i] + rc[j]) or (w[i, j] <= 0.72 and d > 1.05 * (rc[i] + rc[j]))):
                    continue
                if any(w[i, k] >= 0.25 and w[j, k] >= 0.25 and np.linalg.norm(x[i] - x[k]) < d
                       and np.linalg.norm(x[j] - x[k]) < d for k in range(n) if k not in (i, j)):
                    continue
                pairs.append((i, j))
    core = {a for p in pairs for a in p}
    core |= {j for i in list(core) for j in range(n) if w[i, j] >= 0.5}
    core = sorted(a for a in core if at.numbers[a] > 1)
    out[f.stem] = {"xyz": str(f.resolve()), "pairs": pairs, "core": core, "step": STEP.get(f.stem, "")}
    print(f.stem, pairs, flush=True)
json.dump(out, open(dst, "w"), indent=1)
