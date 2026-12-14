"""CYLview's HoukMol preset, reproduced as a POV-Ray scene and rendered with POV-Ray.

Every number below is from CYLview 1.0 (render_function.povgen/output_atom/output_bond and
modules/style.set_houkmol_style, decompiled from the local install): atom radius 0.375 x covalent,
CYLview element colours (1 decimal, as CYLview writes them), Plastic finish with ambient raised to
0.6 for quadrants, black thin bonds (r = 0.09 Å), three black quadrant tori per atom (q_size 5),
TS bonds as black dashes (r = 0.45 x 0.09, 0.2 Å steps, every other one drawn), one white light at
twice the upper-left corner, white background.

Two additions CYLview does not have: bonds whose GFN2-xTB Wiberg order falls in [DELOC_LO, DELOC_HI]
get a dashed second line (an order near 1.5), and distance labels are drawn after rendering.
POV-Ray: `micromamba create -n povray -c conda-forge povray`, or set $POVRAY.
"""
from __future__ import annotations

import os
import shutil
import subprocess
import tempfile
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw, ImageFont

from labile.engines import tb
from labile.molecule import Molecule

DELOC_LO, DELOC_HI = 1.3, 1.7
# CYLview atoms_table.dat: colour, covalent radius
TABLE = {"H": ((1.0, 1.0, 1.0), 0.40), "C": ((0.75, 0.75, 0.75), 0.77), "N": ((0.40, 0.40, 1.00), 0.75),
         "O": ((1.0, 0.0, 0.0), 0.73), "F": ((0.0, 1.0, 0.0), 0.72), "S": ((1.0, 1.0, 0.0), 1.02)}
B_THICK = 0.09          # bond_thickness 2 ("Thin")
Q_SIZE = 5              # quadrant thickness setting
FINISH = {"specular": 0.4, "roughness": 0.02, "diffuse": 0.5, "ambient": 0.6}  # Plastic + quadrants


def povray_exe() -> str:
    for c in (os.environ.get("POVRAY"), shutil.which("povray"),
              str(Path.home() / "micromamba/envs/povray/bin/povray")):
        if c and Path(c).exists():
            return c
    raise RuntimeError("POV-Ray not found: micromamba create -n povray -c conda-forge povray, or set $POVRAY")


def _c1(x):  # CYLview writes atom colours with %1.1f
    return float(f"{x:.1f}")


def _dashes(a, b, r, rgb):
    """CYLview TS dash: int(d/0.2) steps, segments 0,2,4,... drawn."""
    d = np.linalg.norm(b - a)
    n = max(int(d / 0.2), 1)
    step = (b - a) / n
    out = []
    for i in range(0, n, 2):
        p, q = a + step * i, a + step * min(i + 1, n)
        out.append(f"cylinder{{<{p[0]:.6f},{p[1]:.6f},{p[2]:.6f}>,<{q[0]:.6f},{q[1]:.6f},{q[2]:.6f}>,{r:.4f}"
                   f" pigment{{color rgb<{rgb[0]:.2f},{rgb[1]:.2f},{rgb[2]:.2f}>}} finish{{F_normal}} no_shadow}}")
    return out


def _side(P, i, j, bonds, ring):
    """Screen-plane unit vector from bond i-j toward where its second line goes: the ring centre if there is
    one, else the side holding the other substituents (as ChemDraw draws a chain double bond)."""
    a, b = P[i], P[j]
    m = (a + b) / 2
    if ring:
        tgt = P[ring].mean(0)
    else:
        nb = [k for x, y in bonds for k, o in ((y, x), (x, y)) if o in (i, j) and k not in (i, j)]
        tgt = P[nb].mean(0) if nb else m + np.array([0.0, 1.0, 0.0])
    u = b - a
    us = np.array([u[0], u[1], 0.0]) / np.linalg.norm(u[:2])
    v = tgt - m
    v[2] = 0.0
    v -= us * (v @ us)
    n = np.linalg.norm(v)
    return v / n if n > 1e-6 else np.array([-us[1], us[0], 0.0])


def scene(el, Q, bonds, ts_bonds, deloc, ring, bg=(1, 1, 1), ts_rgb=(0, 0, 0), size=(1600, 1600), pad=0.7,
          bounds=None, double=()):
    """POV source. Q: (n,3) view-frame coordinates, x right, y up, z toward the viewer. `bounds` = (lo, hi) in
    view x/y (Å) fixes the frame, so several structures render at one scale."""
    P = Q * np.array([1, 1, -1])  # POV is left-handed; CYLview writes -z
    lo, hi = (P[:, :2].min(0) - pad, P[:, :2].max(0) + pad) if bounds is None else (np.asarray(bounds[0]) - pad, np.asarray(bounds[1]) + pad)
    c = (lo + hi) / 2
    w, h = hi - lo
    W, H = size
    if w / h > W / H:
        h = w * H / W
    else:
        w = h * W / H
    P = P - np.array([c[0], c[1], 0])
    L = [f"camera{{orthographic location <0,0,-100> look_at <0,0,0> right x*{w:.5f} up y*{h:.5f}}}",
         f"light_source{{<{2 * P[:, 0].min():.5f},{2 * P[:, 1].max():.5f},{P[:, 2].min() - 10:.5f}> color rgb<1,1,1>}}",
         f"background{{color rgbt<{bg[0]:.2f},{bg[1]:.2f},{bg[2]:.2f},1>}}"  # transparent: +UA,
         "#declare F_normal = finish{" + " ".join(f"{k} {v:.3f}" for k, v in FINISH.items()) + "}",
         "#declare F_flat = finish{specular 0.001 roughness 0.020 diffuse 0.800 ambient 0.800}"]
    qt = Q_SIZE / 1000.0
    for i, e in enumerate(el):
        rgb, cov = TABLE[e]
        r = cov * 0.375
        x, y, z = P[i]
        L.append(f"sphere{{<{x:.6f},{y:.6f},{z:.6f}>,{r:.6f} pigment{{color rgb<{_c1(rgb[0])},{_c1(rgb[1])},"
                 f"{_c1(rgb[2])}>}} finish{{F_normal}} no_shadow}}")
        for rot, t in (("<90,0,0>", qt * 2.2), ("<-30,0,0>", qt), ("<-30,0,90>", qt)):
            L.append(f"torus{{{r:.3f},{t:.4f} rotate {rot} translate <{x:.6f},{y:.6f},{z:.6f}> "
                     "pigment{color rgb<0,0,0>} finish{F_flat} no_shadow}")
    for i, j in bonds:
        a, b = P[i], P[j]
        L.append(f"cylinder{{<{a[0]:.6f},{a[1]:.6f},{a[2]:.6f}>,<{b[0]:.6f},{b[1]:.6f},{b[2]:.6f}>,{B_THICK:.3f}"
                 " pigment{color rgb<0,0,0>} finish{F_normal} no_shadow}")
        if (i, j) in deloc:  # second, dashed line toward the ring centre: order ~1.5
            # offset in the screen plane, toward the projected ring centre, so the second line sits beside
            # the bond at its depth; a 3D offset hides it behind the bond when the ring lies behind it
            off = _side(P, i, j, bonds, ring) * 0.24
            L += _dashes(a + off + (b - a) * 0.2, b + off - (b - a) * 0.2, 0.45 * B_THICK, (0, 0, 0))
        elif (i, j) in double:  # order ~2: second solid line, inset, on the substituent side
            off = _side(P, i, j, bonds, ring if ring and all(k in ring for k in (i, j)) else []) * 0.24
            p, q = a + off + (b - a) * 0.18, b + off - (b - a) * 0.18
            L.append(f"cylinder{{<{p[0]:.6f},{p[1]:.6f},{p[2]:.6f}>,<{q[0]:.6f},{q[1]:.6f},{q[2]:.6f}>,"
                     f"{0.6 * B_THICK:.4f} pigment{{color rgb<0,0,0>}} finish{{F_normal}} no_shadow}}")
    for i, j in ts_bonds:
        L += _dashes(P[i], P[j], 0.45 * B_THICK, ts_rgb)
    to_px = lambda p: ((p[0] / w + 0.5) * W, (0.5 - p[1] / h) * H)
    return "\n".join(L) + "\n", to_px, P


def render(pov: str, out: Path, size=(1600, 1600)):
    with tempfile.TemporaryDirectory() as d:
        src = Path(d) / "scene.pov"
        src.write_text(pov)
        subprocess.run([povray_exe(), f"+I{src}", f"+O{Path(d) / 'out.png'}", f"+W{size[0]}", f"+H{size[1]}",
                        "+A0.1", "+AM2", "+R3", "-D", "+FN", "+Q11", "+UA"], check=True, capture_output=True, cwd=d)
        shutil.copy(Path(d) / "out.png", out)


def label_spot(P, el, bonds, pair, to_px, r_text=0.32):
    """Point near the middle of `pair` with the most clearance from every sphere and bond (2D, Å)."""
    i, j = pair
    a, b = P[i, :2], P[j, :2]
    u = (b - a) / np.linalg.norm(b - a)
    nrm = np.array([-u[1], u[0]])
    segs = [(P[x, :2], P[y, :2]) for x, y in list(bonds) + [pair]]
    rad = np.array([TABLE[e][1] * 0.375 for e in el])

    def seg_d(p, s, t):
        v = t - s
        k = np.clip((p - s) @ v / (v @ v), 0, 1)
        return np.linalg.norm(p - (s + k * v))
    best = None
    for f in np.linspace(0.3, 0.7, 9):
        for side in (1, -1):
            for k in np.linspace(0.35, 0.9, 12):
                p = a + (b - a) * f + side * nrm * k
                clr = min(min(np.linalg.norm(P[:, :2] - p, axis=1) - rad), min(seg_d(p, s, t) for s, t in segs) - B_THICK)
                score = min(clr, r_text) - 0.15 * k  # enough room, then as close to the bond as possible
                if best is None or score > best[0]:
                    best = (score, p)
    return to_px(best[1])


def label(png: Path, items, font_px=62, color=(0, 0, 0)):
    """items: [(text, (px, py))]. CYLview labels are plain black Arial; DejaVu Sans stands in."""
    im = Image.open(png).convert("RGBA")
    dr = ImageDraw.Draw(im)
    try:
        f = ImageFont.truetype("DejaVuSans.ttf", font_px)
    except OSError:
        f = ImageFont.load_default()
    for t, (x, y) in items:
        dr.text((x, y), t, fill=color, font=f, anchor="mm")
    im.save(png)


def view_matrix(X, top, bottom, left_right, rx=0.0, ry=0.0, rz=0.0):
    """Screen up = from the centroid of `bottom` to `top`; screen x along left_right[1]-left_right[0];
    then tilt about x, y, z (degrees)."""
    up = X[top].mean(0) - X[bottom].mean(0)
    up /= np.linalg.norm(up)
    x = X[left_right[1]] - X[left_right[0]]
    x -= up * (x @ up)
    x /= np.linalg.norm(x)
    R = np.array([x, up, np.cross(x, up)])

    def rot(ax, a):
        a = np.radians(a)
        c, s = np.cos(a), np.sin(a)
        i, j = [(1, 2), (0, 2), (0, 1)][ax]
        M = np.eye(3)
        M[i, i] = M[j, j] = c
        M[i, j], M[j, i] = -s, s
        return M
    return rot(2, rz) @ rot(1, ry) @ rot(0, rx) @ R


def orient_like(el, X, ref_xyz):
    """Coordinates of X in the frame of a reference xyz of the same TS (x right, y up, z to the viewer).
    Heavy atoms are matched by element and distance matrix; the fit may mirror X, because a mirror-image
    TS is the same TS drawn from the other face (enantiomer, same energy)."""
    import itertools
    L = [ln.split() for ln in Path(ref_xyz).read_text().splitlines()[2:] if ln.strip()]
    eu, U = [x[0] for x in L], np.array([[float(v) for v in x[1:4]] for x in L])
    hb = [i for i, e in enumerate(el) if e != "H"]
    hu = [i for i, e in enumerate(eu) if e != "H"]
    Db = np.linalg.norm(X[hb][:, None] - X[hb][None], axis=-1)
    Du = np.linalg.norm(U[hu][:, None] - U[hu][None], axis=-1)
    best = None
    for perm in itertools.permutations(range(len(hu))):  # small cores only
        if any(el[hb[k]] != eu[hu[p]] for k, p in enumerate(perm)):
            continue
        s = np.abs(Db - Du[np.ix_(perm, perm)]).sum()
        if best is None or s < best[0]:
            best = (s, perm)
    A, B = X[hb], U[hu][list(best[1])]
    out = None
    for refl in (1, -1):
        M = np.diag([1, 1, refl])
        a, b = A @ M - (A @ M).mean(0), B - B.mean(0)
        u, _, vt = np.linalg.svd(a.T @ b)
        Rm = u @ np.diag([1, 1, np.sign(np.linalg.det(u @ vt))]) @ vt
        rmsd = np.sqrt((((a @ Rm) - b) ** 2).sum(1).mean())
        if out is None or rmsd < out[0]:
            out = (rmsd, (X @ M - (A @ M).mean(0)) @ Rm)
    if out[0] > 0.3:
        raise ValueError(f"{ref_xyz}: heavy-atom fit {out[0]:.2f} Å, not the same TS")
    return out[1]


def wiberg(el, X, method="GFN2-xTB", mult=1):
    mol = Molecule.from_xyz(f"{len(el)}\n\n" + "\n".join(f"{e} {x:.6f} {y:.6f} {z:.6f}" for e, (x, y, z) in
                                                          zip(el, X)), charge=0, mult=mult)
    return tb.singlepoint(mol, method=method).bond_orders(0.05)
