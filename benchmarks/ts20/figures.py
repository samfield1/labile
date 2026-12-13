"""Draft figures for the talk from results/*.jsonl and results/summary.json -> figures/ts20_*.png

    python figures.py
"""
import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

sys.path.insert(0, "/home/smansfield/.claude/skills/figure-style")
from kernel import apply_figure_style, panel_letter, strip_with_median  # noqa: E402

HERE = Path(__file__).resolve().parent
OUT = HERE.parents[1] / "figures"
OUT.mkdir(exist_ok=True)
HARTREE_KCAL = 627.509474

ENGINES = [("oracle", "ceiling:\nrelax from\nDFT TS"), ("M0", "button\nas shipped"),
           ("M0c", "calibrated\nlengths"), ("M2", "partial-bond\nFF only"),
           ("M4", "FF ensemble\n+ GFN1"), ("M5", "+ CREST\nconformers"), ("SEAM", "SEAM\n(prior art)")]
FOCAL = __import__("os").environ.get("FOCAL", "M5")
GREY, FOCAL_C, CEIL_C, PRIOR_C = "#9a9a9a", "#1f5fa8", "#4d9a6a", "#b5651d"


def color(e):
    return {"oracle": CEIL_C, FOCAL: FOCAL_C, "SEAM": PRIOR_C}.get(e, GREY)


def load():
    res = {}
    for f in sorted((HERE / "results").glob("*.jsonl")):
        for line in f.read_text().splitlines():
            r = json.loads(line)
            res.setdefault(r["engine"], {})[r["ts"]] = r
    for f in sorted((HERE / "results" / "gfn2").glob("*.jsonl")):
        for line in f.read_text().splitlines():
            r = json.loads(line)
            if "E_GFN2-xTB" in r and r["ts"] in res.get(r["engine"], {}):
                res[r["engine"]][r["ts"]]["E_GFN2-xTB"] = r["E_GFN2-xTB"]
    return res


def fig_fidelity(res):
    apply_figure_style(sizes=(8, 7, 6))
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 3.0), gridspec_kw={"width_ratios": [1.6, 1]})
    eng = [e for e, _ in ENGINES if e in res]
    lab = [dict(ENGINES)[e] for e in eng]
    core = [[r["core_rmsd"] for r in res[e].values() if "error" not in r and r.get("pairs")] for e in eng]
    strip_with_median(a, lab, core, colors=[color(e) for e in eng])
    a.axhline(0.25, color="k", lw=0.6, ls=":")
    a.text(-0.45, 0.27, "0.25 Å", ha="left", va="bottom", fontsize=6)
    a.set_ylabel("reaction-centre RMSD to DFT TS (Å)")
    a.set_ylim(0, min(2.0, max(max(c) for c in core) * 1.05))
    a.set_title("Right basin: 0.08 Å. From a drawing: the conformer search decides", loc="left")
    n = len(core[0])
    a.text(0.0, -0.32, f"n = {n} published TSs (28 older + 59 from 2025-26 total syntheses)",
           transform=a.transAxes, fontsize=6)
    tm = [[max(r["s"], 1e-2) for r in res[e].values() if "error" not in r and "s" in r] for e in eng if e != "oracle"]
    lab_t = [dict(ENGINES)[e] for e in eng if e != "oracle"]
    strip_with_median(b, lab_t, tm, colors=[color(e) for e in eng if e != "oracle"])
    b.set_yscale("log")
    b.set_yticks([0.1, 1, 10, 100])
    b.set_yticklabels(["0.1", "1", "10", "100"])
    b.set_ylabel("button time per TS (s, one core)")
    b.set_title("Wall time", loc="left")
    a.tick_params(axis="x", labelsize=6)
    b.set_xticks(range(len(lab_t)))
    b.set_xticklabels([t.replace("\n", " ") for t in lab_t], rotation=35, ha="right", fontsize=6)
    panel_letter(a, "a", dx=-0.12)
    panel_letter(b, "b", dx=-0.22)
    fig.tight_layout()
    fig.savefig(OUT / "ts20_fidelity.png", dpi=300)
    return fig


def fig_selectivity():
    apply_figure_style(sizes=(8, 7, 6))
    summ = json.loads((HERE / "results" / "summary.json").read_text())
    rows = [r for r in summ["selectivity"] if r["ddG"] is not None]
    panels = [("dft/GFN2", "at the published DFT TS"), ("oracle/GFN2", "restrained min., DFT basin"),
              (FOCAL + "/GFN2", "lobile button, drawing only")]
    fig, axs = plt.subplots(1, 3, figsize=(7.2, 2.6), sharex=True, sharey=True)
    lim = 20
    for ax, (key, title) in zip(axs, panels):
        xs, ys = [], []
        for r in rows:
            v = r.get(key)
            if v is None:
                continue
            x, y = r["ddG"], float(np.clip(v, -lim + 0.5, lim - 0.5))
            ok = v > 0
            ax.scatter([x], [y], s=18, color=FOCAL_C if ok else "white", edgecolor=FOCAL_C if ok else "#c0392b",
                       linewidth=1.0, marker="o" if abs(v) < lim else "^", zorder=3)
            xs.append(x)
            ys.append(v)
        ax.plot([0, 14], [0, 14], color="k", lw=0.6, ls=":")
        ax.axhline(0, color="k", lw=0.5)
        ax.set_xlim(-0.5, 14.5)
        ax.set_ylim(-lim, lim)
        sign = sum(y > 0 for y in ys)
        mae = np.mean([abs(y - x) for x, y in zip(xs, ys)]) if xs else float("nan")
        ax.set_title(title, loc="left")
        ax.text(0.97, 0.04, f"sign {sign}/{len(ys)}\nMAE {mae:.1f} kcal/mol", transform=ax.transAxes,
                ha="right", va="bottom", fontsize=6)
        ax.set_xlabel("published DFT ΔΔG‡ (kcal/mol)")
    axs[0].set_ylabel("GFN2 ΔE, minor − major\n(kcal/mol)")
    axs[0].text(0.02, 0.97, "open = wrong sign; ▲ = off scale", transform=axs[0].transAxes, fontsize=6, va="top")
    for k, ax in enumerate(axs):
        panel_letter(ax, "abc"[k], dx=-0.12, dy=1.06)
    fig.tight_layout()
    fig.savefig(OUT / "ts20_selectivity.png", dpi=300)
    return fig


def fig_overlay(res, ts="13-collinoketones__TS1", eng=FOCAL):
    """Showcase: DFT TS and the button's structure, superposed on the reaction centre, projected."""
    apply_figure_style(sizes=(8, 7, 6))
    refs = json.loads((HERE.parents[1] / "data" / "ts20" / "all" / "refs.json").read_text())
    ref = refs[ts]
    lines = (HERE.parents[1] / "data" / "ts20" / "all" / ref["xyz"]).read_text().split("\n")
    n = int(lines[0])
    el = [ln.split()[0] for ln in lines[2:2 + n]]
    X = np.array([[float(v) for v in ln.split()[1:4]] for ln in lines[2:2 + n]])
    r = res[eng][ts]
    Y = np.array([[float(v) for v in ln.split()[1:]] for ln in r["xyz"].strip().split("\n")])
    core = ref["core"]
    pa, pb = Y[core] - Y[core].mean(0), X[core] - X[core].mean(0)
    u, _, vt = np.linalg.svd(pa.T @ pb)
    R = u @ np.diag([1, 1, np.sign(np.linalg.det(u @ vt))]) @ vt
    Y = (Y - Y[core].mean(0)) @ R + X[core].mean(0)
    # project on the plane of the two largest principal axes of the reference heavy atoms
    heavy = [k for k, e in enumerate(el) if e != "H"]
    c0 = X[heavy].mean(0)
    _, _, v = np.linalg.svd(X[heavy] - c0)
    P = lambda Z: (Z - c0) @ v[:2].T  # noqa: E731
    fig, ax = plt.subplots(figsize=(3.4, 3.0))
    for Z, col, lw, labl in ((X, "#555555", 2.2, "DFT TS (published)"), (Y, FOCAL_C, 1.0, "lobile, from the drawing")):
        Q = P(Z)
        for i in heavy:
            for j in heavy:
                if i < j and np.linalg.norm(X[i] - X[j]) < 1.75:
                    ax.plot(Q[[i, j], 0], Q[[i, j], 1], color=col, lw=lw, solid_capstyle="round", label=labl)
                    labl = None
        for i, j in ref["pairs"]:
            ax.plot(Q[[i, j], 0], Q[[i, j], 1], color=col, lw=lw, ls="--")
    ax.set_aspect("equal")
    ax.axis("off")
    ax.legend(loc="upper left", bbox_to_anchor=(0.0, -0.02), frameon=False, fontsize=6, ncol=2)
    ax.set_title(f"{ts.split('__')[0][3:]} {ts.split('__')[1]}: core {r['core_rmsd']:.2f} Å, "
                 f"forming bond {r['d_out'][0]:.2f} vs {r['d_ref'][0]:.2f} Å", loc="left", fontsize=7)
    fig.tight_layout()
    fig.savefig(OUT / "ts20_overlay.png", dpi=300)
    return fig


if __name__ == "__main__":
    res = load()
    fig_fidelity(res)
    fig_selectivity()
    fig_overlay(res)
    print("wrote", sorted(p.name for p in OUT.glob("ts20_*.png")))
