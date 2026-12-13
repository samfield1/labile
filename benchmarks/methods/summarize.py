"""Summarise results_*.jsonl into a markdown table (parsing only, no compute).

    python summarize.py results_dir/
A method "keeps" a TS when Sella from the DFT TS ends at a first-order saddle (1 imaginary mode)
with every forming/breaking pair within 0.20 A of DFT. Reaction-centre RMSD is reported alongside.
"""
import json
import sys
from pathlib import Path
from statistics import median

d = Path(sys.argv[1])
rows = {}
for f in sorted(d.glob("results_*.jsonl")):
    for r in map(json.loads, f.open()):
        rows.setdefault(r["method"], {})[r["ts"]] = r

order = ["GFN2-xTB", "GFN1-xTB", "GFN-FF", "AIMNet2", "MACE-OFF23-M", "ANI-2x"]
methods = [m for m in order if m in rows]
tss = sorted({t for m in methods for t in rows[m]}, key=lambda t: (not t.startswith(("DA", "Beck")), t))


def keeps(r):
    return r.get("nimag") == 1 and r.get("max_dpair", 9) <= 0.20


def cell(r):
    if r is None:
        return "—"
    if "skip" in r:
        return f"n/a ({r['skip']})"
    if "error" in r:
        return "error"
    mark = "✅" if keeps(r) else ("🟡" if r.get("nimag") == 1 else "❌")
    return f"{mark} {r['nimag']}i Δ{r['max_dpair']:.2f} / {r['core_rmsd']:.2f}"


print("| TS | step | " + " | ".join(methods) + " |")
print("|---|---|" + "---|" * len(methods))
for t in tss:
    step = next((rows[m][t].get("step", "") for m in methods if t in rows[m]), "")
    print(f"| {t} | {step} | " + " | ".join(cell(rows[m].get(t)) for m in methods) + " |")
print()
print("| method | kept (1 imag, pairs ≤0.20 Å) | 1 imag at all | median max Δpair Å | median core RMSD Å | median s |")
print("|---|---|---|---|---|---|")
for m in methods:
    rs = [r for r in rows[m].values() if "nimag" in r]
    n = len(rows[m])
    print(f"| {m} | {sum(map(keeps, rs))}/{n} | {sum(r['nimag'] == 1 for r in rs)}/{n} | "
          f"{median(r['max_dpair'] for r in rs):.2f} | {median(r['core_rmsd'] for r in rs):.2f} | "
          f"{median(r['s'] for r in rows[m].values()):.0f} |" if rs else f"| {m} | 0/{n} | — | — | — | — |")
