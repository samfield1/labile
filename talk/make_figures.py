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


SCHEME = {"sm": ["793305", "793372"], "product": ["793255"], "rest": []}  # top-level ids in domino_michael_scheme.cdxml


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
        bare = {"sm_bare": DOMINO["sm"][:1], "ts_kin_bare": DOMINO["ts_kin"][:1]}  # slide 3: no ChemDraw captions
        for name, p in CD.split(HERE / "src" / "domino_michael_ts.cdxml", bare, Path(d)).items():
            CD.render(p, out / f"{name}.png")
        for name, p in CD.split_canvas(HERE / "src" / "domino_michael_scheme.cdxml", SCHEME, Path(d)).items():
            CD.render(p, out / f"scheme_{name}.png")
            CD.crop_to_marks(out / f"scheme_{name}.png")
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
    abs_ = {}

    def put(name, xy, align):
        im = np.asarray(Image.open(cd / f"{name}.png").convert("RGBA"))
        abs_[name] = ax.add_artist(AnnotationBbox(OffsetImage(im, zoom=z), xy, frameon=False, box_alignment=align,
                                                  zorder=5))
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
    # The structures go on the slide as separate <img>s (hover); the PNG carries only the curves. Fix the frame
    # (no tight bbox) so figure fractions map straight onto the slide box.
    fig.subplots_adjust(left=0.035, right=0.995, bottom=0.01, top=0.99)
    fig.canvas.draw()
    W, H = fig.bbox.width, fig.bbox.height
    boxes = {"curves": (0.0, 0.0, 1.0, 1.0)}  # (left, top, right, bottom) in figure fractions, y down
    for name, ab in abs_.items():
        e = ab.get_window_extent(fig.canvas.get_renderer())
        boxes[name] = (e.x0 / W, 1 - e.y1 / H, e.x1 / W, 1 - e.y0 / H)
        ab.remove()
    fig.savefig(IMG / "domino_hill.png", bbox_inches=None)
    plt.close(fig)
    L, T = min(b[0] for b in boxes.values()), min(b[1] for b in boxes.values())
    R, B = max(b[2] for b in boxes.values()), max(b[3] for b in boxes.values())
    layout = {n: {"left": (b[0] - L) / (R - L), "top": (b[1] - T) / (B - T), "width": (b[2] - b[0]) / (R - L),
                  "height": (b[3] - b[1]) / (B - T)} for n, b in boxes.items()}
    _domino_html(layout, (R - L) * W / ((B - T) * H))


def _domino_html(layout, aspect, html=HERE / "index.html", height=452, top=224):
    """Write slide 2's figure block (between the domino markers in index.html): curves PNG plus one hoverable <img>
    per structure, and the general scheme split into hoverable SM/product layers over the reagents."""
    def pct(v):
        return f"{100 * v:.3f}%"
    c = layout.pop("curves")
    imgs = "\n".join(f'    <img class="hov" src="img/cd/{n}.png" alt="{n}" style="left:{pct(d["left"])}; top:{pct(d["top"])}; '
                     f'width:{pct(d["width"])}">' for n, d in layout.items())
    curves = (f'<img class="curves" src="img/domino_hill.png" style="left:{pct(c["left"])}; top:{pct(c["top"])}; '
              f'width:{pct(c["width"])}; height:{pct(c["height"])}" alt="energy diagram: the kinetic TS is lower and gives '
              'the less stable product; the thermal TS is higher and gives the more stable product">')
    from PIL import Image
    full = Image.open(IMG / "cd" / "scheme_rest.png").size  # every layer shares this canvas (split_canvas)
    layers = []
    for n, alt in (("rest", "reagents: HCO2Et, KOtBu; then Ph3CO(CH2)2CHO, DBU"), ("sm", "(+)-dihydrocarvone"),
                   ("product", "bicyclic aldol product")):
        im = Image.open(IMG / "cd" / f"scheme_{n}.png").convert("RGBA")
        sx, sy = full[0] / im.width, full[1] / im.height  # layers can differ by a few px; map onto one canvas
        x0, y0, x1, y1 = im.getbbox()
        im.crop((x0, y0, x1, y1)).save(IMG / "cd" / f"scheme_{n}_crop.png")
        cls = ' class="hov"' if n != "rest" else ""
        layers.append(f'    <img{cls} src="img/cd/scheme_{n}_crop.png" alt="{alt}" style="left:{pct(x0 * sx / full[0])}; '
                      f'top:{pct(y0 * sy / full[1])}; width:{pct((x1 - x0) * sx / full[0])}">')
    layers = "\n".join(layers)
    block = f"""<!-- domino:begin (generated by make_figures.domino_hill) -->
  <div class="overlay" style="top:90px; height:136px; aspect-ratio:{full[0] / full[1]:.4f}">
{layers}
  </div>
  <div class="overlay" style="top:{top}px; height:{height}px; aspect-ratio:{aspect:.4f}">
    {curves}
{imgs}
  </div>
  <!-- domino:end -->"""
    import re
    text = html.read_text()
    html.write_text(re.sub(r"<!-- domino:begin.*?<!-- domino:end -->", lambda m: block, text, flags=re.S))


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


def _da_view(ts, view):
    """The DA TS in the hero view: elements, coords, forming pairs, the six ring atoms, view-frame coords."""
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
    return el, X, pairs, diene + phile, Q


def _houk(el, X, Q, pairs, ring, name, size, bounds=None, labels=True, mult=1, force_deloc=(), force_double=()):
    import houkmol as H
    D = np.linalg.norm(X[:, None] - X[None], axis=-1)
    cov = np.array([H.TABLE[e][1] for e in el])
    bonds = [(i, j) for i in range(len(el)) for j in range(i + 1, len(el))
             if D[i, j] < 1.15 * (cov[i] + cov[j]) and (i, j) not in pairs]
    w = H.wiberg(el, X, mult=mult) if not force_deloc else {}  # radical SCF in tblite can hang; explicit bonds skip it
    deloc = {b for b in bonds if H.DELOC_LO <= w.get(b, 0) <= H.DELOC_HI} | {tuple(sorted(b)) for b in force_deloc}
    if w:
        double = {b for b in bonds if w.get(b, 0) > H.DELOC_HI} - deloc
    else:  # no Wiberg (radicals): terminal O on C is a carbonyl
        deg = np.bincount(np.array(bonds).ravel(), minlength=len(el))
        double = {(i, j) for i, j in bonds if {el[i], el[j]} == {"C", "O"} and deg[i if el[i] == "O" else j] == 1}
    double |= {tuple(sorted(b)) for b in force_double}
    print(name, "1.5 bonds:", sorted((b, round(w.get(b, 0), 2)) for b in deloc), "double:", sorted(double))
    pov, to_px, P = H.scene(el, Q, bonds, pairs, deloc, ring, size=size, bounds=bounds, double=double)
    H.render(pov, IMG / name, size)
    if labels and pairs:
        H.label(IMG / name, [(f"{D[i, j]:.2f}", H.label_spot(P, el, bonds, (i, j), to_px)) for i, j in pairs])


def hero(ts, name, view=HERE / "src" / "hero_view.xyz", size=(1600, 1600)):
    """Title-slide structure: labile's restrained TS in CYLview's HoukMol style (talk/houkmol.py), forming
    bonds dashed with their lengths; GFN2-xTB Wiberg orders of 1.3-1.7 get a dashed second line (~1.5)."""
    el, X, pairs, ring, Q = _da_view(ts, view)
    _houk(el, X, Q, pairs, ring, name, size)


def gs_ts(ts="DA-cp-acrolein-endo", view=HERE / "src" / "hero_view.xyz", size=(1200, 1000), tilt=(-30, 0)):
    """Slide 3: the endo cycloadduct (GFN2-xTB minimum, talk/src/da_endo_product_gfn2.xyz) and the TS, same view
    and same scale. The product is fitted onto the TS's heavy atoms in the view frame (same atom order)."""
    el, X, pairs, ring, Q = _da_view(ts, view)
    L = [ln.split() for ln in (HERE / "src" / "da_endo_product_gfn2.xyz").read_text().splitlines()[2:] if ln.strip()]
    assert [x[0] for x in L] == el, "product atom order must match the TS"
    Xp = np.array([[float(v) for v in x[1:4]] for x in L])
    hv = [i for i, e in enumerate(el) if e != "H"]
    a, b = Xp[hv] - Xp[hv].mean(0), Q[hv] - Q[hv].mean(0)
    u, _, vt = np.linalg.svd(a.T @ b)
    Rm = u @ np.diag([1, 1, np.sign(np.linalg.det(u @ vt))]) @ vt
    Qp = (Xp - Xp[hv].mean(0)) @ Rm + Q[hv].mean(0)
    if tilt:  # same extra rotation for both, about screen x then y (degrees)
        ax_, ay_ = np.radians(tilt)
        Rx = np.array([[1, 0, 0], [0, np.cos(ax_), -np.sin(ax_)], [0, np.sin(ax_), np.cos(ax_)]])
        Ry = np.array([[np.cos(ay_), 0, np.sin(ay_)], [0, 1, 0], [-np.sin(ay_), 0, np.cos(ay_)]])
        Q, Qp = Q @ (Ry @ Rx).T, Qp @ (Ry @ Rx).T
    span = np.max([np.ptp(Q[:, :2], 0), np.ptp(Qp[:, :2], 0)], 0)  # one scale for both, each centred on itself

    def box(q):
        c = (q[:, :2].min(0) + q[:, :2].max(0)) / 2
        return c - span / 2, c + span / 2
    _houk(el, Xp, Qp, [], ring, "gs_da.png", size, box(Qp))
    _houk(el, X, Q, pairs, ring, "ts_da.png", size, box(Q), labels=False)


def pgd2_ts(name="drawing.png", size=(1400, 1400)):
    """Slide 4: PGD2 radical 5-exo TS (07-pgd2__TS-1-anti-anti, labile's GFN1-restrained structure), HoukMol,
    in the view of Samuel's editor screenshot (talk/src/pgd2_view.xyz, fitted to it at 3 px RMS). Doublet.
    The attacked alkene is drawn as a 1.5 bond."""
    import houkmol as H
    ts = "07-pgd2__TS-1-anti-anti"
    el, X = F._xyz(F.load()["oracle"][ts])
    pairs = [(2, 19)]
    Q = H.orient_like(el, X, HERE / "src" / "pgd2_view.xyz")
    D = np.linalg.norm(X[:, None] - X[None], axis=-1)
    cov = np.array([H.TABLE[e][1] for e in el])
    nb = lambda i: [j for j in range(len(el)) if j != i and D[i, j] < 1.15 * (cov[i] + cov[j]) and {i, j} != {2, 19}]  # noqa: E731
    def n_o(j):
        return sum(el[k] == "O" for k in nb(j))
    # radical end carries the ester carbon (two O); the other end is the alkene carbon
    alk = next(a for a in pairs[0] if not any(el[j] == "C" and n_o(j) == 2 for j in nb(a)))
    other = next(j for j in nb(alk) if el[j] == "C" and n_o(j) == 0)
    ring = [a for a in range(len(el)) if el[a] == "C" and D[a, list(pairs[0])].min() < 2.6]
    _houk(el, X, Q, pairs, ring, name, size, mult=2, force_deloc=[(alk, other)])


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
