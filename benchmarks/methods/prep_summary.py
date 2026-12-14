"""Summarise prepbench results into PREP_RESULTS.md and the auto section of docs/GAP-EVIDENCE.md.

    python prep_summary.py results/prep/ results/results_GFN1-xTB.jsonl
"""
import datetime
import json
import re
import statistics
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
GAP = HERE.parents[1] / "docs" / "GAP-EVIDENCE.md"
ORDER = ["perturb0.1_-", "perturb0.2_-", "perturb0.3_-", "embed_sella_auto", "embed_sella_face",
         "qc_sella_auto", "qc_sella_face", "guided_auto", "guided_face", "auto_ts_auto", "auto_ts_face"]
LABEL = {"perturb0.1_-": "DFT TS + 0.1 Å noise", "perturb0.2_-": "DFT TS + 0.2 Å noise",
         "perturb0.3_-": "DFT TS + 0.3 Å noise",
         "embed_sella_auto": "drawing → Sella", "embed_sella_face": "drawing (right face) → Sella",
         "qc_sella_auto": "drawing → Quick clean → Sella",
         "qc_sella_face": "drawing (right face) → Quick clean → Sella",
         "guided_auto": "drawing → guided TS (labile button)",
         "guided_face": "drawing (right face) → guided TS",
         "auto_ts_auto": "drawing → auto TS (scan + Sella)", "auto_ts_face": "drawing (right face) → auto TS"}


def cell(r):
    if r is None:
        return ""
    if "error" in r:
        return "💥 " + r["error"].split(":")[0]
    mark = "✅" if r["hit"] else ("🟡" if r.get("nimag") == 1 else "❌")
    return f"{mark} {r['nimag']}i Δ{r['max_dpair']:.2f} / {r['core_rmsd']:.2f}"


def main(prep_dir, gfn1_file):
    runs = {}
    for f in sorted(Path(prep_dir).glob("*.jsonl")):
        key = f.stem
        runs[key] = {r["ts"]: r for r in map(json.loads, open(f))}
    keys = [k for k in ORDER if k in runs] + sorted(k for k in runs if k not in ORDER)
    held = set()
    if Path(gfn1_file).exists():
        for r in map(json.loads, open(gfn1_file)):
            if r.get("nimag") == 1 and r.get("max_dpair", 9) <= 0.20:
                held.add(r["ts"])
    tss = sorted({t for v in runs.values() for t in v})
    lines = [f"# Automatic TS-preparation benchmark ({datetime.date.today()})", "",
             "GFN1-xTB throughout (gas). Each cell: ✅ hit (1 imaginary, forming/breaking pairs within "
             "0.20 Å and reaction-centre RMSD ≤ 0.30 Å of DFT), 🟡 one imaginary but a different saddle, "
             "❌ not a first-order saddle, 💥 crashed; then imaginary count, max Δpair Å / core RMSD Å. "
             "'held' = GFN1 keeps this saddle when started AT the DFT TS (if not, no preparation can "
             "succeed at GFN1). Script: benchmarks/methods/prepbench.py.", "",
             "| TS | step | held | " + " | ".join(LABEL.get(k, k) for k in keys) + " |",
             "|---|---|---|" + "---|" * len(keys)]
    for t in tss:
        step = next((v[t].get("step") or "" for v in runs.values() if t in v), "")
        lines.append(f"| {t} | {step} | {'yes' if t in held else 'no'} | "
                     + " | ".join(cell(runs[k].get(t)) for k in keys) + " |")
    lines += ["", "| pipeline | hits / all | hits / GFN1-held | crashed | median s | max s |", "|---|---|---|---|---|---|"]
    summary = []
    for k in keys:
        rs = list(runs[k].values())
        hits = sum(r["hit"] for r in rs)
        hh = sum(r["hit"] for r in rs if r["ts"] in held)
        nh = sum(1 for r in rs if r["ts"] in held)
        err = sum("error" in r for r in rs)
        s = [r["s"] for r in rs]
        row = (LABEL.get(k, k), f"{hits}/{len(rs)}", f"{hh}/{nh}", err,
               round(statistics.median(s)), round(max(s)))
        summary.append(row)
        lines.append("| " + " | ".join(map(str, row)) + " |")
    out = HERE / "PREP_RESULTS.md"
    out.write_text("\n".join(lines) + "\n")
    print("\n".join(lines[-len(keys) - 2:]))

    # gap log: replace the auto block in place so reruns don't duplicate it
    block = ["<!-- prepbench:auto:start -->",
             f"### {datetime.date.today()} — automatic drawing → TS benchmark (auto-generated)",
             "From a drawing (fresh 3D embedding, forming/breaking bonds at 0.5), how often does each "
             "labile route reach the DFT saddle at GFN1-xTB? Full table: "
             "`benchmarks/methods/PREP_RESULTS.md`.", "",
             "| route | hits / all | hits where GFN1 holds the saddle | crashed | median s |",
             "|---|---|---|---|---|"]
    block += [f"| {a} | {b} | {c} | {d} | {e} |" for a, b, c, d, e, _ in summary]
    fails = []
    for k in keys:
        for t, r in sorted(runs[k].items()):
            if not r["hit"] and t in held:
                why = r.get("error", "").split(":")[0] or (
                    "lost saddle" if r.get("nimag") != 1 else
                    f"other saddle (Δpair {r['max_dpair']:.2f}, core {r['core_rmsd']:.2f})")
                fails.append(f"{t} [{LABEL.get(k, k)}]: {why}")
    block += ["", f"Failures where GFN1 itself holds the saddle ({len(fails)}; these are preparation "
              "failures, the gap a TS force field would target):", ""]
    block += [f"- {x}" for x in fails[:60]]
    if len(fails) > 60:
        block.append(f"- … {len(fails) - 60} more in PREP_RESULTS.md")
    block.append("<!-- prepbench:auto:end -->")
    txt = GAP.read_text()
    new = "\n".join(block)
    if "<!-- prepbench:auto:start -->" in txt:
        txt = re.sub(r"<!-- prepbench:auto:start -->.*?<!-- prepbench:auto:end -->", lambda _: new, txt,
                     flags=re.DOTALL)
    else:
        txt = txt.replace("## Failures and friction along the way", new + "\n\n## Failures and friction along the way")
    GAP.write_text(txt)
    print(f"wrote {out} and updated {GAP}")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else str(HERE / "results" / "results_GFN1-xTB.jsonl"))
