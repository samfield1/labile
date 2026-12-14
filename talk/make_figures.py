"""Slide-sized figures for the talk -> talk/img/*.png. Numbers come from the benchmark results.

    uv run python talk/make_figures.py
"""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "benchmarks" / "ts20"))
import figures as F  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

sys.path.insert(0, str(HERE))
IMG = HERE / "img"
IMG.mkdir(exist_ok=True)
GOLD, CORAL, GREY, INK = "#FFC951", "#EF634F", "#b4b4b4", "#222222"


def slide_style():
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 14, "axes.spines.top": False,
                         "axes.spines.right": False, "axes.edgecolor": "#444444", "savefig.dpi": 200,
                         "savefig.bbox": "tight", "savefig.transparent": False})


def hill():
    """Two competing barriers: the lower transition state wins."""
    slide_style()
    fig, ax = plt.subplots(figsize=(9, 5))
    x = np.linspace(0, 1, 400)
    for h, col, lab, end in ((1.0, F.FOCAL_C, "major product", -0.55), (1.35, CORAL, "minor product", -0.25)):
        y = h * np.exp(-((x - 0.5) / 0.16) ** 2) + end / (1 + np.exp(-(x - 0.72) * 30))
        ax.plot(x, y, color=col, lw=4)
        ax.text(0.5, h + 0.07, "‡", ha="center", va="bottom", fontsize=26, color=col)
        ax.text(1.02, end, lab, ha="left", va="center", fontsize=16, color=col, fontweight="bold")
    ax.annotate("", xy=(0.62, 1.35), xytext=(0.62, 1.0), arrowprops=dict(arrowstyle="<->", lw=1.5, color=INK))
    ax.plot([0.5, 0.65], [1.0, 1.0], color=INK, lw=0.8, ls=":")
    ax.plot([0.5, 0.65], [1.35, 1.35], color=INK, lw=0.8, ls=":")
    ax.text(0.64, 1.175, " ΔΔG‡", va="center", fontsize=18)
    ax.text(0.02, 0.06, "starting\nmaterial", fontsize=16, va="bottom")
    ax.text(0.36, 1.45, "transition states", ha="right", fontsize=16, color="#555555")
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_ylabel("energy", fontsize=16)
    ax.set_xlabel("reaction", fontsize=16)
    ax.set_ylim(-0.75, 1.6)
    ax.set_xlim(0, 1.32)
    fig.savefig(IMG / "hill.png")
    plt.close(fig)


# Domino Michael (Ninomiya, Nagasawa, Iwabuchi, Chem. Sci. 2025, 16, 15707): ids of each structure + caption in
# talk/src/domino_michael_ts.cdxml (Samuel's drawing)
DOMINO = {"sm": ["131", "793245"], "ts_kin": ["793247", "793298"], "ts_thermo": ["793299", "793349"],
          "p_kin": ["176", "218"], "p_thermo": ["220", "262"]}


def chemdraw_pieces():
    """Render the domino-Michael structures and the general scheme with ChemDraw -> talk/img/cd/*.png.
    Needs Windows ChemDraw; the PNGs are committed so the deck rebuilds without it."""
    import tempfile

    import chemdraw as CD
    out = IMG / "cd"
    out.mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory() as d:
        for name, p in CD.split(HERE / "src" / "domino_michael_ts.cdxml", DOMINO, Path(d)).items():
            CD.render(p, out / f"{name}.png")
    CD.render(HERE / "src" / "domino_michael_scheme.cdxml", IMG / "domino_scheme.png")


def domino_hill():
    """Kinetic vs thermodynamic control on the domino Michael: the kinetic TS is lower, its product is higher.
    Schematic energies (no numbers); structures are Samuel's ChemDraw, rendered by chemdraw_pieces()."""
    from matplotlib.offsetbox import AnnotationBbox, OffsetImage
    from PIL import Image
    slide_style()
    fig, ax = plt.subplots(figsize=(13.0, 5.0))
    x = np.linspace(0, 1, 500)
    hk, ht = 0.85, 1.35
    ek, et = -0.30, -1.45  # product wells: kinetic higher, thermal lower
    for col, xc, h, end in ((F.FOCAL_C, 0.37, hk, ek), (CORAL, 0.63, ht, et)):
        y = h * np.exp(-((x - xc) / 0.11) ** 2) + end / (1 + np.exp(-(x - (xc + 0.17)) * 30))
        ax.plot(x, y, color=col, lw=4, solid_capstyle="round")
    xa = 0.80
    ax.plot([0.37, xa + 0.02], [hk, hk], color=INK, lw=0.8, ls=":")
    ax.plot([0.63, xa + 0.02], [ht, ht], color=INK, lw=0.8, ls=":")
    ax.annotate("", xy=(xa, ht), xytext=(xa, hk), arrowprops={"arrowstyle": "<->", "lw": 1.5, "color": INK})
    ax.text(xa + 0.012, (hk + ht) / 2, "ΔΔG‡", va="center", ha="left", fontsize=17)
    cd = IMG / "cd"
    z = 0.25  # one zoom for every structure, so they keep ChemDraw's relative scale

    def put(name, xy, align):
        im = np.asarray(Image.open(cd / f"{name}.png").convert("RGBA"))
        ax.add_artist(AnnotationBbox(OffsetImage(im, zoom=z), xy, frameon=False, box_alignment=align, zorder=5))
    put("sm", (0.06, 0.06), (0.5, 0.0))
    put("ts_kin", (0.37, hk + 0.08), (0.5, 0.0))
    put("ts_thermo", (0.63, ht + 0.08), (0.5, 0.0))
    put("p_kin", (1.03, ek - 0.12), (0.0, 0.0))
    put("p_thermo", (1.03, et), (0.0, 0.55))
    ax.set_xticks([])
    ax.set_yticks([])
    ax.spines["bottom"].set_visible(False)
    ax.set_ylabel("energy", fontsize=16)
    ax.set_ylim(-2.25, 2.3)
    ax.set_xlim(-0.07, 1.25)
    fig.savefig(IMG / "domino_hill.png")
    plt.close(fig)


def saddles():
    """Fast methods started AT the DFT TS: how many saddles do they keep? (28 TSs, Sella)"""
    slide_style()
    data = [("GFN1-xTB", 17), ("ANI-2x", 13), ("AIMNet2", 12), ("MACE-OFF23", 10), ("GFN2-xTB", 9), ("GFN-FF", 0)]
    fig, ax = plt.subplots(figsize=(9, 5))
    names = [d[0] for d in data][::-1]
    vals = [d[1] for d in data][::-1]
    cols = [F.FOCAL_C if n == "GFN1-xTB" else GREY for n in names]
    ax.barh(names, [28] * len(vals), color="#f0f0f0", height=0.62)
    ax.barh(names, vals, color=cols, height=0.62)
    for i, v in enumerate(vals):
        ax.text(v + 0.4, i, f"{v}/28", va="center", fontsize=15,
                color=F.FOCAL_C if names[i] == "GFN1-xTB" else "#555555",
                fontweight="bold" if names[i] == "GFN1-xTB" else "normal")
    ax.set_xlim(0, 28)
    ax.set_xticks([])
    ax.spines["bottom"].set_visible(False)
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", length=0, labelsize=16)
    ax.set_xlabel("DFT saddle points kept", fontsize=15)
    fig.savefig(IMG / "saddles.png")
    plt.close(fig)


def overlay(ts, name):
    slide_style()
    res = F.load()
    fig, ax = plt.subplots(figsize=(7, 6))
    F._overlay(ax, res, ts, "oracle", label="labile", lw=(10.0, 2.4), ref_color="#c4c4c4")
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, -0.08), ncol=2, frameon=False, fontsize=15)
    fig.savefig(IMG / name)
    plt.close(fig)


def pair(paper, step, name):
    slide_style()
    rows = F._pair_numbers()
    refs = json.loads((F.HERE.parents[1] / "data" / "ts20" / "all" / "refs.json").read_text())
    r = next(x for x in rows if x["paper"] == paper and x["step"].startswith(step))
    fig = plt.figure(figsize=(5.2, 2.5))
    gs = fig.add_gridspec(1, 2, wspace=0.05)
    axes = F._draw_pair(fig, gs[0, 0], gs[0, 1], r, refs, "", 0, values=False)
    for ax, w in zip(axes, ("major", "minor")):
        ax.set_title(w, fontsize=11, pad=2)
        for t in ax.texts:
            t.set_visible(False)
    F._rescale(fig)
    fig.savefig(IMG / name, dpi=350)
    plt.close(fig)


def hero(ts, name, view=HERE / "src" / "hero_view.xyz", size=(1600, 1600)):
    """Title-slide structure: labile's restrained TS in CYLview's HoukMol style (talk/houkmol.py), forming
    bonds dashed with their lengths; GFN2-xTB Wiberg orders of 1.3-1.7 get a dashed second line (~1.5)."""
    import houkmol as H
    res = F.load()
    refs = json.loads((F.HERE.parents[1] / "data" / "ts20" / "all" / "refs.json").read_text())
    el, X = F._xyz(res["oracle"][ts])
    pairs = [tuple(sorted(p)) for p in refs[ts]["pairs"]]
    react = sorted({a for p in pairs for a in p})
    diene = [i for i in range(len(el)) if el[i] == "C" and i in refs[ts]["core"]][:4]  # C1-C4 of the diene
    phile = [a for a in react if a not in diene]
    if isinstance(view, (str, Path)):  # orient onto a saved xyz (e.g. exported from the labile viewer)
        Q = H.orient_like(el, X, view)
    else:
        R = H.view_matrix(X, diene, phile, (diene[3], diene[0]), *view)
        Q = (X - X.mean(0)) @ R.T
    D = np.linalg.norm(X[:, None] - X[None], axis=-1)
    cov = np.array([H.TABLE[e][1] for e in el])
    bonds = [(i, j) for i in range(len(el)) for j in range(i + 1, len(el))
             if D[i, j] < 1.15 * (cov[i] + cov[j]) and (i, j) not in pairs]
    w = H.wiberg(el, X)
    deloc = {b for b in bonds if H.DELOC_LO <= w.get(b, 0) <= H.DELOC_HI}
    pov, to_px, P = H.scene(el, Q, bonds, pairs, deloc, diene + phile, size=size)
    H.render(pov, IMG / name, size)
    items = [(f"{D[i, j]:.2f}", H.label_spot(P, el, bonds, (i, j), to_px)) for i, j in pairs]
    H.label(IMG / name, items)


def stamp_versions(html=HERE / "index.html"):
    """Append ?v=<content hash> to every img/ src so browsers and GitHub Pages fetch a changed figure."""
    import hashlib
    import re

    def sub(m):
        f = HERE / m.group(1)
        v = hashlib.sha1(f.read_bytes()).hexdigest()[:8] if f.exists() else None
        return f'src="{m.group(1)}?v={v}"' if v else m.group(0)
    text = html.read_text()
    html.write_text(re.sub(r'src="(img/[^"?]+)(?:\?v=[^"]*)?"', sub, text))


if __name__ == "__main__":
    hero("DA-cp-acrolein-endo", "hero_da.png")
    hill()
    domino_hill()
    saddles()
    overlay("03-palhinine__32a-TS", "overlay_palhinine.png")
    pair("07-pgd2", "5-exo radical cyclization (5l, rev", "pair_pgd2_5l.png")
    pair("04-leptosphin", "HPESW aldol", "pair_leptosphin.png")
    F.fig_pairs(panel_b=False, out="ts20_scoreboard.png", title=False)
    import shutil
    shutil.copy(F.OUT / "ts20_scoreboard.png", IMG / "scoreboard.png")
    stamp_versions()
    print(sorted(p.name for p in IMG.glob("*.png")))
