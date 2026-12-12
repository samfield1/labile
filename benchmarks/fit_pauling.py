"""Fit the effective Pauling c for partial bonds: r = r1 - c ln(n), with n the GFN2 Wiberg order
at a TS geometry. Data: every partial pair in the Boger/Houk reference TSs (DFT geometries) plus
GFN2 Diels-Alder TSs. Output per element pair and pooled; written to benchmarks/pauling_fit.json.

This makes the user's float order mean the same thing as the computed Wiberg order shown next
to it, so "0.5" drawn by hand lands where a 0.5 Wiberg bond sits at a real TS.
"""
import json, math, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).parent))
import boger  # noqa: E402
from lobile.elements import covalent_radius  # noqa: E402
from lobile.engines import tb  # noqa: E402

rows = []
for lab in boger.TS_SYSTEM:
    m, _ = boger.read_ref(lab)
    pairs, _ = boger.partial_pairs(m)
    r = tb.singlepoint(m, boger.METHOD, boger.SOLVENT)
    for i, j in pairs:
        zi, zj = sorted((int(m.numbers[i]), int(m.numbers[j])))
        d = float(np.linalg.norm(m.coords[i] - m.coords[j]))
        w = float(r.wbo[i, j])
        r1 = covalent_radius(zi) + covalent_radius(zj)
        rows.append({"ts": lab, "pair": f"{zi}-{zj}", "d": d, "wbo": w, "r1": r1,
                     "c": (d - r1) / (-math.log(w))})
out = {"rows": rows, "fits": {}}
for key in sorted({r["pair"] for r in rows}) + ["all"]:
    sel = [r for r in rows if key == "all" or r["pair"] == key]
    x = np.array([-math.log(r["wbo"]) for r in sel])
    y = np.array([r["d"] - r["r1"] for r in sel])
    c = float((x @ y) / (x @ x))  # through origin: r(1) = r1
    resid = y - c * x
    out["fits"][key] = {"c": c, "n": len(sel), "rms_A": float(np.sqrt((resid ** 2).mean()))}
    print(f"{key:6s} n={len(sel):2d} c={c:.3f} A  rms {np.sqrt((resid**2).mean()):.3f} A   (Pauling 0.30 rms "
          f"{np.sqrt(((y - 0.3 * x) ** 2).mean()):.3f})")
Path(__file__).with_name("pauling_fit.json").write_text(json.dumps(out, indent=1))
