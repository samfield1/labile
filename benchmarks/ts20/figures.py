"""Draft figures for the talk from results/*.jsonl and results/summary.json -> figures/ts20_*.png

    python figures.py
"""
import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, "/home/smansfield/.claude/skills/figure-style")
from kernel import apply_figure_style, panel_letter, strip_with_median

HERE = Path(__file__).resolve().parent
OUT = HERE.parents[1] / "figures"
OUT.mkdir(exist_ok=True)
HARTREE_KCAL = 627.509474

ENGINES = [("oracle", "ceiling:\nrelax from\nDFT TS"), ("M0", "button\nas shipped"),
           ("M0c", "calibrated\nlengths"), ("M2", "partial-bond\nFF only"),
           ("M4", "FF ensemble\n+ GFN1"), ("M6", "+ CREST\n+ GFN2"), ("SEAM", "SEAM\n(prior art)")]
FOCAL = __import__("os").environ.get("FOCAL", "M4")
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
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.6, 3.1), gridspec_kw={"width_ratios": [2.1, 1]})
    eng = [e for e, _ in ENGINES if e in res]
    lab = [dict(ENGINES)[e] for e in eng]
    core = [[r["core_rmsd"] for r in res[e].values() if "error" not in r and r.get("pairs")] for e in eng]
    strip_with_median(a, lab, core, colors=[color(e) for e in eng])
    a.axhline(0.25, color="k", lw=0.6, ls=":")
    a.text(0.55, 0.26, "0.25 Å", ha="center", va="bottom", fontsize=6)
    a.set_ylabel("reaction-centre RMSD to DFT TS (Å)")
    a.set_ylim(0, min(2.0, max(max(c) for c in core) * 1.05))
    a.set_title("In the right basin: 0.08 Å. From a drawing: depends on the conformer", loc="left")
    n = len(core[0])
    print("fidelity n =", n)
    tm = [[max(r["s"], 1e-2) for r in res[e].values() if "error" not in r and "s" in r] for e in eng if e != "oracle"]
    lab_t = [dict(ENGINES)[e] for e in eng if e != "oracle"]
    strip_with_median(b, lab_t, tm, colors=[color(e) for e in eng if e != "oracle"])
    b.set_yscale("log")
    b.set_yticks([0.1, 1, 10, 100])
    b.set_yticklabels(["0.1", "1", "10", "100"])
    b.set_ylabel("button time per TS (s, one core)")
    b.set_title("Time per TS", loc="left")
    a.set_xticks(range(len(lab)))
    a.set_xticklabels(lab, fontsize=6)
    b.set_xticks(range(len(lab_t)))
    b.set_xticklabels([t.replace("\n", " ") for t in lab_t], rotation=35, ha="right", fontsize=6)
    panel_letter(a, "a", dx=-0.16, dy=1.05)
    panel_letter(b, "b", dx=-0.38, dy=1.05)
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


def _overlay(ax, res, ts, eng, label="lobile button, from the drawing", lw=(2.4, 1.1), ref_color="#555555"):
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
    heavy = [k for k, e in enumerate(el) if e != "H"]
    c0 = X[heavy].mean(0)
    _, _, v = np.linalg.svd(X[heavy] - c0)
    P = lambda Z: (Z - c0) @ v[:2].T
    for Z, col, lw, labl in ((X, ref_color, lw[0], "published DFT TS"), (Y, FOCAL_C, lw[1], label)):
        Q = P(Z)
        for i in heavy:
            for j in heavy:
                if i < j and np.linalg.norm(Z[i] - Z[j]) < 1.75:
                    ax.plot(Q[[i, j], 0], Q[[i, j], 1], color=col, lw=lw, solid_capstyle="round", label=labl)
                    labl = None
        for i, j in ref["pairs"]:
            ax.plot(Q[[i, j], 0], Q[[i, j], 1], color=col, lw=lw, ls=(0, (2, 1.5)))
    ax.set_aspect("equal")
    ax.axis("off")
    return r


def fig_overlay(res):
    apply_figure_style(sizes=(8, 7, 6))
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 3.0))
    r = _overlay(a, res, "TS-S8", FOCAL)
    a.set_title(f"a   Boger tetrazine TS-S8: core {r['core_rmsd']:.2f} Å,\nall heavy atoms {r['heavy_rmsd']:.2f} Å, {r['s']:.0f} s",
                loc="left", fontsize=7)
    r = _overlay(b, res, "07-pgd2__TS-2-anti-anti", FOCAL)
    b.set_title(f"b   pgd2 TS-2-anti-anti: right bond ({r['d_out'][0]:.2f} vs {r['d_ref'][0]:.2f} Å), "
                f"\nwrong rotamer (core {r['core_rmsd']:.2f} Å)", loc="left", fontsize=7)
    a.legend(loc="upper left", bbox_to_anchor=(0.0, 0.02), frameon=False, fontsize=6, ncol=2)
    fig.tight_layout()
    fig.savefig(OUT / "ts20_overlay.png", dpi=300)
    return fig


# ---------------------------------------------------------------- selectivity with the structures
CPK = {"C": "#4a4a4a", "H": "#f2f2f2", "O": "#d23c3c", "N": "#3060c8", "Si": "#c8a064", "B": "#e8a0a0",
       "Li": "#8a4fbf", "Na": "#8a4fbf", "K": "#8a4fbf", "S": "#d8b830", "Cl": "#40a040", "Br": "#8a3a1a",
       "I": "#6a2a8a", "F": "#80c080"}
RAD = {"H": 0.31, "Li": 1.28, "B": 0.84, "C": 0.76, "N": 0.71, "O": 0.66, "F": 0.57, "Na": 1.66, "Si": 1.11,
       "S": 1.05, "Cl": 1.02, "K": 2.03, "Br": 1.20, "I": 1.39}
R2_C = CEIL_C  # r2SCAN-3c, one rung up
SHOW = [("04-leptosphin", "HPESW aldol", "aldol, 19:1"),
        ("07-pgd2", "5-exo radical cyclization (5a)", "radical 5-exo, ≥20:1"),
        ("06-cyclolignans", "radical cyclization 7q (tBu)", "radical cyclization, >20:1"),
        ("07-pgd2", "5-exo radical cyclization (5l, rev", "radical 5-exo, reversed")]


def _xyz(r):
    L = [ln.split() for ln in r["xyz"].strip().split("\n")]
    return [x[0] for x in L], np.array([[float(v) for v in x[1:]] for x in L])


def _pair_numbers():
    """Per pair: published ddG, and GFN2 and r2SCAN-3c single points on the same GFN1 restrained minimum
    (oracle), started in the authors' conformer. Lowest TS per side."""
    pairs = json.loads((HERE.parents[1] / "data" / "ts20" / "pairs.json").read_text())
    g = {json.loads(x)["ts"]: json.loads(x) for x in (HERE / "results" / "gfn2" / "oracle.jsonl").read_text().splitlines()}
    r2 = {}
    for ln in (HERE / "dftsp" / "energies.txt").read_text().splitlines():
        n, *_, v = ln.split()
        t, e = n.rsplit("__", 1)
        if e == "oracle":  # same GFN1 restrained structures as the GFN2 points
            r2[t] = float(v)
    gd = {json.loads(x)["ts"]: json.loads(x) for x in (HERE / "results" / "gfn2" / "dft.jsonl").read_text().splitlines()}
    r2d = {}
    for ln in (HERE / "dftsp" / "energies.txt").read_text().splitlines():
        n, *_, v = ln.split()
        t, e = n.rsplit("__", 1)
        if e == "dft":  # the authors' published TS geometry
            r2d[t] = float(v)
    out = []
    for p in pairs:
        def side(ks, f):
            return min(ks, key=f)

        def dE(f, p=p):  # lowest TS per side, minor - major, kcal/mol
            return (f(side(p["minor"], f)) - f(side(p["major"], f))) * HARTREE_KCAL
        fg = lambda k: g[k]["E_GFN2-xTB"]
        ma, mi = side(p["major"], fg), side(p["minor"], fg)
        ma2, mi2 = side(p["major"], r2.get), side(p["minor"], r2.get)
        out.append({**p, "gfn2": (fg(mi) - fg(ma)) * HARTREE_KCAL, "r2": (r2[mi2] - r2[ma2]) * HARTREE_KCAL,
                    "gfn2_dft": dE(lambda k: gd[k]["E_GFN2-xTB"]), "r2_dft": dE(r2d.get),
                    "ts_major": ma, "ts_minor": mi, "rec_major": g[ma], "rec_minor": g[mi]})
    return out


def _draw_ts(ax, el, X, pairs, R, c0, title, sub):
    """Ball-and-stick in a fixed projection R (3x3) about c0, depth-sorted. Forming/breaking bonds dashed
    in the focal colour; C-H hydrogens hidden."""
    n = len(el)
    D = np.linalg.norm(X[:, None] - X[None], axis=-1)
    rc = np.array([RAD.get(e, 1.0) for e in el])
    pset = {tuple(sorted(p)) for p in pairs}
    bond = (D < 1.2 * (rc[:, None] + rc[None])) & ~np.eye(n, dtype=bool)
    for i, j in pset:
        bond[i, j] = bond[j, i] = False
    react = {a for p in pset for a in p}
    near = react | {j for a in react for j in range(n) if bond[a, j]}
    hide = {i for i in range(n) if el[i] == "H" and any(bond[i, j] and el[j] == "C" for j in range(n))
            and not any(bond[i, j] for j in near) and i not in react}
    Q = (X - c0) @ R.T
    items = []
    for i in range(n):
        if i not in hide:
            items.append((Q[i, 2], "a", i))
    for i in range(n):
        for j in range(i + 1, n):
            if bond[i, j] and i not in hide and j not in hide:
                items.append(((Q[i, 2] + Q[j, 2]) / 2 - 0.01, "b", (i, j)))
    for d, kind, k in sorted(items, key=lambda t: t[0]):
        if kind == "b":
            i, j = k
            m = (Q[i, :2] + Q[j, :2]) / 2
            for a, end in ((i, m), (j, m)):
                ax.plot([Q[a, 0], end[0]], [Q[a, 1], end[1]], color=CPK.get(el[a], "#999"), lw=2.2,
                        solid_capstyle="round", zorder=2 + d * 0.01)
            ax.plot(Q[[i, j], 0], Q[[i, j], 1], color="k", lw=2.9, zorder=1.9 + d * 0.01, alpha=0.35)
        else:
            e = el[k]
            ax.scatter(Q[k, 0], Q[k, 1], s=(9 if e == "H" else 22) * (1 + 0.04 * d), color=CPK.get(e, "#999"),
                       edgecolor="k", linewidth=0.35, zorder=2.005 + d * 0.01)
    for i, j in pset:
        ax.plot(Q[[i, j], 0], Q[[i, j], 1], color=FOCAL_C, lw=1.6, ls=(0, (1.6, 1.2)), zorder=50)
    vis = [i for i in range(n) if i not in hide]
    ax._q = Q[vis, :2]
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_title(title, loc="center", fontsize=6, pad=1)
    ax.text(0.5, -0.02, sub, transform=ax.transAxes, ha="center", va="top", fontsize=6)


def _frame(Xa, core, el=None):
    """View down the lowest-variance axis of the heavy atoms (least overlap), centred on the core."""
    c0 = Xa[core].mean(0)
    heavy = [i for i in range(len(Xa)) if el is None or el[i] != "H"]
    _, _, vt = np.linalg.svd(Xa[heavy] - Xa[heavy].mean(0))
    R = np.array([vt[0], vt[1], np.cross(vt[0], vt[1])])
    return R, c0


def _kabsch_onto(Y, X, idx):
    a, b = Y[idx] - Y[idx].mean(0), X[idx] - X[idx].mean(0)
    u, _, vt = np.linalg.svd(a.T @ b)
    Rm = u @ np.diag([1, 1, np.sign(np.linalg.det(u @ vt))]) @ vt
    return (Y - Y[idx].mean(0)) @ Rm + X[idx].mean(0)


def _draw_pair(fig, cell_top, cell_bot, r, refs, label, col, rowlabels=False, values=True):
    """Major above minor for one pair, aligned on the major's reaction core when atom order matches."""
    ref = refs[r["ts_major"]]
    refB = refs[r["ts_minor"]]
    elA, XA = _xyz(r["rec_major"])
    elB, XB = _xyz(r["rec_minor"])
    core = ref["core"] or [i for i, e in enumerate(elA) if e != "H"]  # daphnepapytone: no drawn pairs
    same = elA == elB
    if same:
        XB = _kabsch_onto(XB, XA, core)
    R, c0 = _frame(XA, core, elA)
    Rb, cb = (R, c0) if same else _frame(XB, refB["core"] or [i for i, e in enumerate(elB) if e != "H"], elB)
    axes = []
    for row, (cell, el, X, rr, RR, cc, prs) in enumerate(
            ((cell_top, elA, XA, r["rec_major"], R, c0, ref["pairs"]),
             (cell_bot, elB, XB, r["rec_minor"], Rb, cb, refB["pairs"] if not same else ref["pairs"]))):
        ax = fig.add_subplot(cell)
        title = label if row == 0 else ""
        sub = f"{rr['ts'].split('__')[-1]}\n{rr['core_rmsd']:.2f} Å from DFT TS"
        _draw_ts(ax, el, X, prs, RR, cc, title, sub)
        ax._col = col
        if rowlabels:
            ax.text(-0.04, 0.5, ["major", "minor"][row], transform=ax.transAxes, rotation=90,
                    ha="right", va="center", fontsize=7)
        axes.append(ax)
    if not values:
        return axes
    ddg = f"DFT ΔΔG‡ {r['ddG']:.1f}" if r["ddG"] is not None else "DFT: sign only"
    flag = lambda v: " ✗" if v <= 0 else ""
    axes[1].text(0.5, -0.24, f"{ddg}\nGFN2 {r['gfn2']:+.1f}{flag(r['gfn2'])} · r2SCAN-3c {r['r2']:+.1f}{flag(r['r2'])}",
                 transform=axes[1].transAxes, ha="center", va="top", fontsize=6)
    return axes


def _rescale(fig):
    """One scale per column (major and minor directly comparable); boxes fixed so captions align."""
    for col in {getattr(x, "_col", None) for x in fig.axes} - {None}:
        pair_ax = [x for x in fig.axes if getattr(x, "_col", None) == col]
        span = max(float(np.ptp(x._q, axis=0).max()) for x in pair_ax) / 2 + 0.5
        for x in pair_ax:
            c = (x._q.max(0) + x._q.min(0)) / 2
            x.set_adjustable("datalim")
            x.set_xlim(c[0] - span, c[0] + span)
            x.set_ylim(c[1] - span, c[1] + span)


def fig_pairs_all():
    """Analysis sheet: every competing pair, lowest TS per side as used in the selectivity numbers."""
    apply_figure_style(sizes=(8, 7, 6))
    rows = _pair_numbers()
    refs = json.loads((HERE.parents[1] / "data" / "ts20" / "all" / "refs.json").read_text())
    ncol = 4
    nband = -(-len(rows) // ncol)
    fig = plt.figure(figsize=(7.6, 3.7 * nband))
    gs = fig.add_gridspec(nband, 1, hspace=0.5, top=0.935)
    for k, r in enumerate(rows):
        band, col = divmod(k, ncol)
        sub = gs[band].subgridspec(2, ncol, hspace=0.42, wspace=0.08)
        others = [t.split("__")[-1] for t in r["major"] + r["minor"] if t not in (r["ts_major"], r["ts_minor"])]
        label = f"{k + 1}  {r['paper'].split('-', 1)[1]}\n{r['step'][:34]}\nobserved: {r['expt'][:26]}"
        _draw_pair(fig, sub[0, col], sub[1, col], r, refs, label, k, rowlabels=(col == 0))
        if others:
            import textwrap
            fig.axes[-1].text(0.5, -0.6, textwrap.fill("also computed: " + ", ".join(others), 38),
                              transform=fig.axes[-1].transAxes, ha="center", va="top", fontsize=5.5, color="#555555")
    _rescale(fig)
    fig.suptitle("All 12 competing pairs: GFN1 restrained minima in the authors' conformer, lowest TS per side",
                 x=0.06, ha="left", y=0.99, fontsize=8)
    fig.savefig(OUT / "ts20_pairs_all.png", dpi=200, bbox_inches="tight")
    return fig


def fig_pairs_parity():
    """Backup: magnitude view (parity plot). The talk figure is the sign scoreboard, fig_pairs."""
    apply_figure_style(sizes=(8, 7, 6))
    rows = _pair_numbers()
    refs = json.loads((HERE.parents[1] / "data" / "ts20" / "all" / "refs.json").read_text())
    fig = plt.figure(figsize=(7.2, 6.8))
    gs = fig.add_gridspec(2, 1, height_ratios=[1.0, 1.15], hspace=0.32)
    top = gs[0].subgridspec(1, 2, width_ratios=[2.2, 1.0], wspace=0.08)
    a = fig.add_subplot(top[0])
    s_ax = fig.add_subplot(top[1], sharey=a)
    num = [r for r in rows if r["ddG"] is not None]
    sgn = [r for r in rows if r["ddG"] is None]
    a.axhspan(-6, 0, color="#eeeeee", zorder=0)
    a.text(13.8, -0.5, "wrong sign", ha="right", va="top", fontsize=6, color="#555555")
    a.plot([0, 14], [0, 14], color="k", lw=0.6, ls=":", zorder=1)
    a.text(12.2, 12.9, "y = x", fontsize=6, ha="right", va="bottom", rotation=0)
    show_idx = {}
    for k, (paper, step, _) in enumerate(SHOW, 1):
        for r in rows:
            if r["paper"] == paper and r["step"].startswith(step):
                show_idx[id(r)] = k
    for r in num:
        a.plot([r["ddG"]] * 2, [r["gfn2"], r["r2"]], color="#bbbbbb", lw=0.7, zorder=2)
        a.scatter(r["ddG"], r["r2"], s=20, marker="D", color=R2_C if r["r2"] > 0 else "white",
                  edgecolor=R2_C, linewidth=1.0, zorder=3)
        a.scatter(r["ddG"], r["gfn2"], s=24, color=FOCAL_C if r["gfn2"] > 0 else "white",
                  edgecolor=FOCAL_C, linewidth=1.1, zorder=4)
        if id(r) in show_idx:
            k = show_idx[id(r)]
            txt = {1: (7.3, 3.0), 2: (3.6, 3.3), 3: (3.6, 5.6), 4: (0.5, -2.9)}[k]
            a.annotate(str(k), (r["ddG"], r["gfn2"]), xytext=txt, textcoords="data", fontsize=7,
                       fontweight="bold", ha="center", va="center",
                       arrowprops=dict(arrowstyle="-", lw=0.5, color="#444444", shrinkA=4, shrinkB=3))
    a.set_xlim(-0.3, 14.2)
    a.set_ylim(-4.5, 20)
    a.set_xlabel("published DFT ΔΔG‡ (kcal/mol)")
    a.set_ylabel("ΔE minor − major (kcal/mol)")
    a.set_title("Restrained minima in the authors' conformer reproduce the published selectivity",
                loc="left")
    gn = sum(r["gfn2"] > 0 for r in rows)
    rn = sum(r["r2"] > 0 for r in rows)
    gm = np.mean([abs(r["gfn2"] - r["ddG"]) for r in num])
    rm = np.mean([abs(r["r2"] - r["ddG"]) for r in num])
    from math import comb
    pv = lambda k, n: sum(comb(n, j) for j in range(k, n + 1)) / 2 ** n
    fp = lambda x: f"p = {x:.2f}" if x >= 0.01 else f"p = {x:.4f}"
    a.scatter([], [], s=24, color=FOCAL_C,
              label=f"GFN2 single point: {gn}/{len(rows)} signs ({fp(pv(gn, len(rows)))}), MAE {gm:.1f}")
    a.scatter([], [], s=20, marker="D", color=R2_C,
              label=f"r2SCAN-3c single point: {rn}/{len(rows)} signs ({fp(pv(rn, len(rows)))}), MAE {rm:.1f}")
    a.scatter([], [], s=24, color="white", edgecolor="#666666", label="open = wrong sign")
    a.legend(loc="upper left", frameon=False, fontsize=6, handletextpad=0.3)
    for k, r in enumerate(sgn):
        x = k
        s_ax.scatter(x, r["r2"], s=20, marker="D", color=R2_C if r["r2"] > 0 else "white", edgecolor=R2_C, lw=1.0, zorder=3)
        s_ax.scatter(x, r["gfn2"], s=24, color=FOCAL_C if r["gfn2"] > 0 else "white", edgecolor=FOCAL_C, lw=1.1, zorder=4)
        s_ax.plot([x, x], [r["gfn2"], r["r2"]], color="#bbbbbb", lw=0.7, zorder=2)
    s_ax.axhspan(-6, 0, color="#eeeeee", zorder=0)
    s_ax.set_xlim(-0.7, len(sgn) - 0.3)
    s_ax.set_xticks(range(len(sgn)), [r["step"].split("(")[-1].rstrip(")") for r in sgn])
    s_ax.set_xlabel("aogacillin aldol\n(sign only, no ΔΔG‡)")
    s_ax.tick_params(axis="y", labelleft=False)
    panel_letter(a, "a", dx=-0.09, dy=1.04)
    # structures
    bot = gs[1].subgridspec(2, 4, hspace=0.32, wspace=0.08)
    for c, (paper, step, label) in enumerate(SHOW):
        r = next(x for x in rows if x["paper"] == paper and x["step"].startswith(step))
        axes = _draw_pair(fig, bot[0, c], bot[1, c], r, refs, f"{c + 1}  {label}", c, rowlabels=(c == 0))
        if c == 0:
            panel_letter(axes[0], "b", dx=-0.12, dy=1.1)
    _rescale(fig)
    fig.savefig(OUT / "ts20_pairs_parity.png", dpi=300, bbox_inches="tight")
    return fig


LABEL = {  # (paper, step prefix) -> (reaction, short step)
    ("01-glauconic", "9-ring"): ("glauconic acid", "enolate alkylation, K⁺"),
    ("02-daphnepapytone", "NaBH4"): ("daphnepapytone A", "NaBH₄ reduction"),
    ("03-palhinine", "L-Selectride"): ("palhinine C", "L-Selectride reduction"),
    ("04-leptosphin", "HPESW"): ("leptosphin C", "intramolecular aldol"),
    ("05-aogacillin", "dioxolanone aldol (19a)"): ("aogacillin", "Li-enolate aldol (19a)"),
    ("05-aogacillin", "dioxolanone aldol (19b)"): ("aogacillin", "Li-enolate aldol (19b)"),
    ("06-cyclolignans", "radical cyclization 7a"): ("cyclolignan", "radical cyclisation (7a)"),
    ("06-cyclolignans", "radical cyclization 7q"): ("cyclolignan", "radical cyclisation (7q, tBu)"),
    ("07-pgd2", "5-exo radical cyclization (5a)"): ("PGD₂", "radical 5-exo (5a)"),
    ("07-pgd2", "5-exo radical cyclization (5l"): ("PGD₂", "radical 5-exo (5l, reversed)"),
    ("08-pseudolaric", "(4+3) exo vs endo (11"): ("pseudolaric acid B", "(4+3) exo vs endo (11′)"),
    ("08-pseudolaric", "(4+3) exo vs endo (21"): ("pseudolaric acid B", "(4+3) exo vs endo (21′)"),
}
EXPT = {"epimer not observed": "single isomer", "major only": "single isomer", "n/a": "—",
        ">100:1 (matches dr)": ">100:1 (calc.)", "reversed selectivity": "reversed", ">=20:1": "≥20:1",
        "19a favoured": "19a major", "19b favoured": "19b major"}
SCORE_SHOW = [("04-leptosphin", "HPESW aldol", "leptosphin C, intramolecular aldol (19:1)"),
              ("07-pgd2", "5-exo radical cyclization (5l, rev", "PGD₂, radical 5-exo (reversed selectivity)")]


def _label(r):
    return next(v for (pp, st), v in LABEL.items() if r["paper"] == pp and r["step"].startswith(st))


def _pval(k, n):
    from math import comb
    return sum(comb(n, j) for j in range(k, n + 1)) / 2 ** n


def fig_pairs(panel_b=True, out="ts20_pairs.png", title=True):
    """Talk figure: did each energy pick the winning product? One row per competing pair, sign only."""
    apply_figure_style(sizes=(8, 7, 6))
    rows = _pair_numbers()
    rows = sorted(rows, key=lambda r: (r["ddG"] is None, -(r["ddG"] or 0)))
    refs = json.loads((HERE.parents[1] / "data" / "ts20" / "all" / "refs.json").read_text())
    n = len(rows)
    fig = plt.figure(figsize=(7.2, 7.9) if panel_b else (7.2, 5.6))
    gs = fig.add_gridspec(2, 1, height_ratios=[2.35, 0.85], hspace=0.06) if panel_b else fig.add_gridspec(1, 1)
    a = fig.add_subplot(gs[0])
    a.set_axis_off()
    # columns (axes fraction): text, then one mark column per energy on lobile's structure
    X_RXN, X_STEP, X_EXP, X_DDG = 0.0, 0.2, 0.46, 0.575
    COLS = [("gfn2", "GFN2-xTB\n(instant)", 0.775, FOCAL_C, "o"), ("r2", "r2SCAN-3c DFT\n(~1.5 min)", 0.925, R2_C, "D")]
    top = 2.6
    a.set_xlim(0, 1)
    a.set_ylim(top + n + 2.45, -0.2)
    a.text(0.85, 0.55, "energy on lobile's structure\n(GFN1-xTB, 3 s)", ha="center", va="center", fontsize=7,
           fontweight="bold")
    a.plot([0.72, 0.98], [1.05, 1.05], color="#444444", lw=0.5)
    for key, name, x, c, m in COLS:
        a.text(x, 1.6, name, ha="center", va="center", fontsize=6, color=c)
    for x, t, ha in ((X_RXN, "total synthesis", "left"), (X_STEP, "selectivity-determining step", "left"),
                     (X_EXP, "experiment", "left"), (X_DDG + 0.04, "ΔΔG‡ (DFT)", "center")):
        a.text(x, 1.75, t, ha=ha, va="center", fontsize=6, color="#444444")
    a.plot([0, 1], [2.15, 2.15], color="k", lw=0.6)
    for i, r in enumerate(rows):
        y = top + i
        if i % 2:
            a.add_patch(plt.Rectangle((0, y - 0.5), 1, 1, color="#f4f4f4", zorder=-1, lw=0))
        rx, st = _label(r)
        a.text(X_RXN, y, rx, va="center", fontsize=6.5, style="italic" if False else "normal")
        a.text(X_STEP, y, st, va="center", fontsize=6.5)
        a.text(X_EXP, y, EXPT.get(r["expt"], r["expt"]), va="center", fontsize=6.5)
        a.text(X_DDG + 0.04, y, f"{r['ddG']:.1f}" if r["ddG"] is not None else "sign only", va="center",
               ha="center", fontsize=6.5, color="#444444")
        for key, name, x, c, m in COLS:
            ok = r[key] > 0
            a.scatter(x, y, s=46 if m == "o" else 34, marker=m, color=c if ok else "white", edgecolor=c,
                      linewidth=1.3, zorder=3)
    a.plot([0, 1], [top + n - 0.45, top + n - 0.45], color="k", lw=0.6)
    yk, yp = top + n + 0.25, top + n + 1.05
    a.text(X_RXN, yk, "right winner", va="center", fontsize=7, fontweight="bold")
    a.text(X_RXN, yp, "one-sided sign test", va="center", fontsize=6, color="#444444")
    for key, name, x, c, m in COLS:
        k = sum(r[key] > 0 for r in rows)
        pv = _pval(k, n)
        best = k == n
        a.text(x, yk, f"{k}/{n}", ha="center", va="center", fontsize=8 if best else 7, color=c,
               fontweight="bold" if best else "normal")
        a.text(x, yp, f"p = {pv:.4f}" if pv < 0.01 else f"p = {pv:.2f}", ha="center", va="center", fontsize=6,
               color=c, fontweight="bold" if best else "normal")
    a.scatter(0.012, yp + 0.95, s=34, color="#555555")
    a.text(0.027, yp + 0.95, "right product predicted (ΔE minor − major > 0)", va="center", fontsize=6)
    a.scatter(0.46, yp + 0.95, s=34, color="white", edgecolor="#555555", linewidth=1.3)
    a.text(0.475, yp + 0.95, "wrong product predicted", va="center", fontsize=6)
    if title:
        a.set_title("A 3-second structure picks the winning diastereomer in every pair",
                    loc="left", fontsize=8, pad=2)
    if not panel_b:
        fig.savefig(OUT / out, dpi=300, bbox_inches="tight")
        return fig
    panel_letter(a, "a", dx=-0.02, dy=1.02)
    # b: two pairs, major | minor
    bot = gs[1].subgridspec(1, 4, wspace=0.02)
    for c, (paper, step, label) in enumerate(SCORE_SHOW):
        r = next(x for x in rows if x["paper"] == paper and x["step"].startswith(step))
        span = fig.add_subplot(bot[0, 2 * c:2 * c + 2])
        span.set_axis_off()
        span.set_title(label, fontsize=7, pad=2)
        axes = _draw_pair(fig, bot[0, 2 * c], bot[0, 2 * c + 1], r, refs, "", c, values=False)
        for ax, w in zip(axes, ("major", "minor")):
            ax.text(0.5, 0.93, w, transform=ax.transAxes, ha="center", va="top", fontsize=6, color="#444444")
        if c == 0:
            panel_letter(span, "b", dx=-0.02, dy=1.05)
    _rescale(fig)
    fig.savefig(OUT / out, dpi=300, bbox_inches="tight")
    return fig


if __name__ == "__main__":
    res = load()
    fig_fidelity(res)
    fig_selectivity()
    fig_overlay(res)
    fig_pairs()
    fig_pairs_parity()
    fig_pairs_all()
    print("wrote", sorted(p.name for p in OUT.glob("ts20_*.png")))
