"""Measurements 1 and 2 from results/*.jsonl -> results/summary.json and a markdown block.

    python summarize.py            (reads results/, ../../data/ts20/{all/refs.json,pairs.json})
"""
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE.parents[1] / "data" / "ts20"
TEST = set(json.loads((HERE / "calib.json").read_text())["test_papers"])
HARTREE_KCAL = 627.509474
ENGINE_ORDER = ["dft", "oracle", "oracle2", "M0", "M1", "M0c", "M2", "M3", "M2e", "M4", "M5", "M6", "SEAM"]
ENGINE_NAME = {"dft": "GFN1 at DFT TS (no engine)", "oracle": "CEILING: M0c relax from DFT TS", "M0": "M0 quick_clean (as shipped)",
               "M1": "M1 guided front half", "M0c": "M0c calibrated quick_clean",
               "M2": "M2 partial-bond FF (no QM)", "M3": "M3 FF + GFN1 polish",
               "M2e": "M2e FF ensemble, GFN1-ranked", "M4": "M4 FF ensemble + GFN1 polish", "M5": "M5 M4 + CREST (GFN-FF, constrained)", "M6": "M6 M5 ranked + relaxed at GFN2",
               "oracle2": "CEILING: GFN2 restrained relax from DFT TS",
               "SEAM": "SEAM, MMFF diabats (prior art)"}


def load():
    refs = json.loads((DATA / "all" / "refs.json").read_text())
    res = {}
    files = sorted((HERE / "results").glob("*.jsonl"))
    # rescored copies (results/gfn2/<engine>.jsonl) replace the plain ones
    gfn2 = {f.name: f for f in (HERE / "results" / "gfn2").glob("*.jsonl")}
    files = [gfn2.get(f.name, f) for f in files]
    for f in files:
        for line in f.read_text().splitlines():
            r = json.loads(line)
            res[(r["engine"], r["ts"])] = r
    return refs, res


def split_of(ref):
    if ref.get("set") == "old28":
        return "train"
    return "test" if ref.get("paper") in TEST else "train"


def fidelity(refs, res):
    rows = []
    for eng in ENGINE_ORDER:
        for split in ("train", "test", "all"):
            rs = [r for (e, k), r in res.items() if e == eng and k in refs
                  and (split == "all" or split_of(refs[k]) == split)]
            ok = [r for r in rs if "error" not in r and r.get("pairs")]
            if not rs:
                continue
            med = lambda key: float(np.median([r[key] for r in ok])) if ok else float("nan")  # noqa: E731
            rows.append({"engine": eng, "split": split, "n": len(rs), "n_err": sum("error" in r for r in rs),
                         "n_scored": len(ok), "core_med": med("core_rmsd"), "heavy_med": med("heavy_rmsd"),
                         "derr_med": med("max_abs_derr"),
                         "pass_pct": 100 * sum(r["pass"] for r in ok) / max(1, len(ok)),
                         "core_le_025_pct": 100 * sum(r["core_rmsd"] <= 0.25 for r in ok) / max(1, len(ok)),
                         "derr_le_015_pct": 100 * sum(r["max_abs_derr"] <= 0.15 for r in ok) / max(1, len(ok)),
                         "face_pct": 100 * sum(r["face_ok"] for r in ok) / max(1, len(ok)),
                         "time_med": float(np.median([r["s"] for r in ok])) if ok else float("nan")})
    return rows


def selectivity(refs, res):
    pairs = json.loads((DATA / "pairs.json").read_text())
    out = []
    for p in pairs:
        row = {"paper": p["paper"], "step": p["step"], "ddG": p["ddG"], "expt": p["expt"],
               "split": "test" if p["paper"] in TEST else "train"}
        for eng in ENGINE_ORDER:
            for key, col in (("E_h", eng), ("E_GFN2-xTB", eng + "/GFN2")):
                ema = [res[(eng, k)][key] for k in p["major"] if (eng, k) in res and key in res[(eng, k)]]
                emi = [res[(eng, k)][key] for k in p["minor"] if (eng, k) in res and key in res[(eng, k)]]
                # lowest structure on each side (the conformer the engine would pick)
                row[col] = round((min(emi) - min(ema)) * HARTREE_KCAL, 2) if ema and emi else None
        out.append(row)
    stats = []
    for eng in [e for e in ENGINE_ORDER] + [e + "/GFN2" for e in ENGINE_ORDER]:
        for split in ("train", "test", "all"):
            rs = [r for r in out if r.get(eng) is not None and (split == "all" or r["split"] == split)]
            if not rs:
                continue
            sign = [r[eng] > 0 for r in rs]
            num = [r for r in rs if r["ddG"] is not None]
            mae = float(np.mean([abs(r[eng] - r["ddG"]) for r in num])) if num else float("nan")
            rho = float("nan")
            if len(num) >= 4:
                a = np.argsort(np.argsort([r[eng] for r in num]))
                b = np.argsort(np.argsort([r["ddG"] for r in num]))
                rho = float(np.corrcoef(a, b)[0, 1])
            stats.append({"engine": eng, "split": split, "n_pairs": len(rs), "sign_ok": sum(sign),
                          "mae_vs_dft": mae, "spearman": rho})
    return out, stats


def per_reaction(refs, res):
    rows = []
    for k, ref in refs.items():
        if ref.get("set") != "ts20":
            continue
        row = {"ts": k, "split": split_of(ref), "n_pairs": len(ref.get("pairs", []))}
        for eng in ENGINE_ORDER[1:]:
            r = res.get((eng, k))
            if r is None:
                continue
            row[eng] = "err" if "error" in r else (r.get("core_rmsd"), r.get("max_abs_derr"), r.get("face_ok"))
        rows.append(row)
    return rows


def markdown(fid, sel, sstats):
    L = ["### Measurement 1: structure fidelity (lobile TS structure vs DFT TS)", "",
         "Pass = core RMSD <= 0.25 A and every forming/breaking bond within 0.15 A. Medians over "
         "TSs with at least one drawn half bond. Time is the button only (embedding + minimize), "
         "one core.", "",
         "| engine | split | n | core RMSD | heavy RMSD | max abs d err | core<=0.25 | bonds<=0.15 | pass | right face | time s |",
         "|---|---|---|---|---|---|---|---|---|---|---|"]
    for r in fid:
        if r["engine"] == "dft":
            continue
        L.append(f"| {ENGINE_NAME[r['engine']]} | {r['split']} | {r['n_scored']}/{r['n']} | {r['core_med']:.2f} | "
                 f"{r['heavy_med']:.2f} | {r['derr_med']:.2f} | {r['core_le_025_pct']:.0f}% | "
                 f"{r['derr_le_015_pct']:.0f}% | {r['pass_pct']:.0f}% | {r['face_pct']:.0f}% | {r['time_med']:.2f} |")
    L += ["", "### Measurement 2: instant energy vs selectivity",
          "", "dE = E(minor) - E(major), GFN1-xTB electronic energy, gas phase, kcal/mol, lowest "
          "structure per side. Positive = major favoured (right sign). ddG is the paper's DFT "
          "Gibbs difference in its solvent model: not the same quantity.", "",
          "| paper | step | split | DFT ddG | expt | " + " | ".join(ENGINE_ORDER) + " |",
          "|---|---|---|---|---|" + "---|" * len(ENGINE_ORDER)]
    for r in sel:
        L.append(f"| {r['paper']} | {r['step']} | {r['split']} | {r['ddG']} | {r['expt']} | "
                 + " | ".join("" if r.get(e) is None else f"{r[e]:+.1f}" for e in ENGINE_ORDER) + " |")
    L += ["", "| engine | split | pairs | sign right | MAE vs DFT ddG | Spearman |", "|---|---|---|---|---|---|"]
    for s in sstats:
        L.append(f"| {s['engine']} | {s['split']} | {s['n_pairs']} | {s['sign_ok']}/{s['n_pairs']} | "
                 f"{s['mae_vs_dft']:.1f} | {s['spearman']:.2f} |")
    return "\n".join(L)


if __name__ == "__main__":
    refs, res = load()
    fid = fidelity(refs, res)
    sel, sstats = selectivity(refs, res)
    rx = per_reaction(refs, res)
    (HERE / "results" / "summary.json").write_text(json.dumps(
        {"fidelity": fid, "selectivity": sel, "selectivity_stats": sstats, "per_reaction": rx}, indent=1))
    md = markdown(fid, sel, sstats)
    (HERE / "results" / "summary.md").write_text(md + "\n")
    print(md)
