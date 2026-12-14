"""Title-slide TS in a CYLview-like style (the look of Houk-group TS figures): shaded spheres, cylinder
bonds, forming bonds dashed with their lengths in Å. Bonds whose GFN2-xTB Wiberg order falls in
[DELOC_LO, DELOC_HI] are drawn as one cylinder plus a dashed second line, i.e. order ~1.5.

The bond orders are computed here, in process, with tblite GFN2-xTB on the structure being drawn.
"""
from __future__ import annotations

import matplotlib.patheffects as pe
import matplotlib.pyplot as plt  # noqa: F401
import numpy as np
from matplotlib.patches import Circle, Polygon

from labile.engines import tb
from labile.molecule import Molecule

DELOC_LO, DELOC_HI = 1.3, 1.7  # Wiberg window drawn as "1.5"
COL = {"C": "#9a9a9a", "H": "#f2f2f2", "O": "#ef634f", "N": "#4f7fe0"}
RBALL = {"C": 0.34, "H": 0.22, "O": 0.33, "N": 0.33}  # Å, drawn radius
RCYL = 0.10  # Å, bond cylinder radius
COVR = {"H": 0.31, "C": 0.76, "N": 0.71, "O": 0.66}


def _mix(c, t, to=(1, 1, 1)):
    from matplotlib.colors import to_rgb
    a = np.array(to_rgb(c))
    return tuple(np.clip(a + (np.array(to) - a) * t, 0, 1))


def _sphere(ax, xy, r, color, z):
    """Shaded ball: dark rim to a highlight offset up and left."""
    n = 18
    for k in range(n):
        t = k / (n - 1)
        rr = r * (1 - 0.82 * t)
        off = np.array([-0.32, 0.32]) * r * t
        c = _mix(color, 0.55 * (1 - t) ** 2, (0, 0, 0)) if t < 0.35 else _mix(color, 0.75 * (t - 0.35) ** 1.3)
        ax.add_patch(Circle(xy + off, rr, color=c, lw=0, zorder=z + k * 1e-4))


def _cyl(ax, p, q, color, z, r=RCYL):
    d = q - p
    L = np.linalg.norm(d)
    if L < 1e-6:
        return
    nrm = np.array([-d[1], d[0]]) / L
    for w, c in ((1.0, _mix(color, 0.5, (0, 0, 0))), (0.78, color), (0.38, _mix(color, 0.45))):
        o = nrm * r * w
        sh = nrm * r * (1 - w) * 0.6  # highlight toward the light (upper left)
        if nrm @ np.array([-1, 1]) < 0:
            sh = -sh
        ax.add_patch(Polygon([p + o + sh, q + o + sh, q - o + sh, p - o + sh], closed=True, color=c, lw=0,
                             zorder=z))
        z += 1e-4


def _dashes(ax, p, q, color, z, r, on=0.16, off=0.11, trim=0.0):
    d = q - p
    L = np.linalg.norm(d)
    u = d / L
    s = trim
    while s < L - trim:
        e = min(s + on, L - trim)
        ax.add_patch(Circle(p + u * s, r, color=color, lw=0, zorder=z))
        _cyl(ax, p + u * s, p + u * e, color, z, r)
        ax.add_patch(Circle(p + u * e, r, color=color, lw=0, zorder=z))
        s = e + off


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


def draw(ax, el, X, R, forming, wbo, gold="#FFC951", label_color="#FFC951", fontsize=11, ring=None):
    n = len(el)
    c0 = X.mean(0)
    Q = (X - c0) @ R.T
    D = np.linalg.norm(X[:, None] - X[None], axis=-1)
    rc = np.array([COVR.get(e, 0.8) for e in el])
    bond = (D < 1.2 * (rc[:, None] + rc[None])) & ~np.eye(n, dtype=bool)
    fset = {tuple(sorted(p)) for p in forming}
    for i, j in fset:
        bond[i, j] = bond[j, i] = False
    ringc = Q[ring, :2].mean(0) if ring else Q[:, :2].mean(0)
    persp = lambda z: 1 + 0.035 * z  # mild depth cue in size
    items = [(Q[i, 2], "a", i) for i in range(n)]
    items += [(min(Q[i, 2], Q[j, 2]) - 0.05, "b", (i, j)) for i in range(n) for j in range(i + 1, n) if bond[i, j]]
    items += [(max(Q[i, 2], Q[j, 2]) + 0.3, "f", (i, j)) for i, j in fset]
    for z, kind, k in sorted(items, key=lambda t: t[0]):
        Z = 10 + z
        if kind == "a":
            _sphere(ax, Q[k, :2], RBALL.get(el[k], 0.3) * persp(Q[k, 2]), COL.get(el[k], "#bbb"), Z)
        elif kind == "b":
            i, j = k
            p, q = Q[i, :2], Q[j, :2]
            o = wbo.get((i, j), 1.0)
            off = np.zeros(2)
            if DELOC_LO <= o <= DELOC_HI:
                d = q - p
                nrm = np.array([-d[1], d[0]]) / np.linalg.norm(d)
                if nrm @ (ringc - (p + q) / 2) < 0:
                    nrm = -nrm
                off = -nrm * 0.05
                a, b = p + nrm * 0.22, q + nrm * 0.22
                sh = (b - a) * 0.22
                _dashes(ax, a + sh, b - sh, _mix(COL["C"], 0.35), Z - 0.01, RCYL * 0.6, on=0.10, off=0.10)
            m = (p + q) / 2
            _cyl(ax, p + off, m + off, COL.get(el[i], "#bbb"), Z)
            _cyl(ax, m + off, q + off, COL.get(el[j], "#bbb"), Z + 2e-3)
        else:
            i, j = k
            p, q = Q[i, :2], Q[j, :2]
            ri, rj = RBALL[el[i]], RBALL[el[j]]
            u = (q - p) / np.linalg.norm(q - p)
            _dashes(ax, p + u * ri * 0.9, q - u * rj * 0.9, gold, 60, RCYL * 0.8, on=0.14, off=0.14)
            m = (p + q) / 2
            nrm = np.array([-u[1], u[0]])
            if nrm @ (m - ringc) < 0:
                nrm = -nrm
            ax.text(*_label_spot(m, nrm, u, Q, el), f"{D[i, j]:.2f} Å", color=label_color, fontsize=fontsize, ha="center",
                    va="center", fontweight="bold", family="DejaVu Sans", zorder=70,
                    path_effects=[pe.withStroke(linewidth=4, foreground="black")])
    pad = 0.6
    ax.set_xlim(Q[:, 0].min() - pad, Q[:, 0].max() + pad)
    ax.set_ylim(Q[:, 1].min() - pad, Q[:, 1].max() + pad)
    ax.set_aspect("equal")
    ax.axis("off")


def _label_spot(m, nrm, u, Q, el):
    """Clearest point near the bond midpoint on its outward side: max clearance from every drawn atom."""
    best, spot = -9.0, m + nrm * 0.75
    r = np.array([RBALL.get(e, 0.3) for e in el])
    for ang in np.radians(np.arange(-70, 71, 10)):
        d = nrm * np.cos(ang) + u * np.sin(ang)
        for k in (0.6, 0.75, 0.9, 1.05):
            p = m + d * k
            clr = np.min(np.linalg.norm(Q[:, :2] - p, axis=1) - r) - 0.05 * k
            if clr > best:
                best, spot = clr, p
    return spot


def wiberg(el, X, method="GFN2-xTB"):
    mol = Molecule.from_xyz(f"{len(el)}\n\n" + "\n".join(f"{e} {x:.6f} {y:.6f} {z:.6f}" for e, (x, y, z) in
                                                          zip(el, X)), charge=0, mult=1)
    return tb.singlepoint(mol, method=method).bond_orders(0.05)
