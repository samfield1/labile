"""Goldens for engine/linalg.ts and engine/marching.ts.

Run: uv run python tools/goldens/numeric.py  (from the repo root; needs the labile reference code).
Writes tests/goldens/numeric/{eigh,marching}.json.
Marching-cube fields are stored as base64 little-endian float32 (skimage converts to float32
internally, so the test feeds exactly the same numbers).
"""
import base64
import json
import sys
from pathlib import Path

import numpy as np
from skimage.measure import marching_cubes, mesh_surface_area

sys.path.insert(0, str(Path(__file__).parent))
from cases import ROOT, load  # noqa: E402

from labile import basis, integrals  # noqa: E402
from labile.engines import tb  # noqa: E402
from labile.molecule import Molecule  # noqa: E402

OUT = ROOT / "tests" / "goldens" / "numeric"


def b64(a, dt):
    return base64.b64encode(np.ascontiguousarray(a).astype(dt).tobytes()).decode()


def eigh_case(name, A, orth=False):
    w, v = np.linalg.eigh(A)
    d = {"name": name, "n": A.shape[0], "A": A.tolist(), "w": w.tolist()}
    if orth:
        d["half"] = (v @ np.diag(np.sqrt(w)) @ v.T).tolist()
        d["mhalf"] = (v @ np.diag(1 / np.sqrt(w)) @ v.T).tolist()
    return d


def make_eigh():
    rng = np.random.default_rng(20261214)
    cases = []
    for n in (6, 60):
        B = rng.standard_normal((n, n))
        cases.append(eigh_case(f"random{n}", (B + B.T) / 2))
    # exactly degenerate: Q diag(1,1,1,2,2,5,5,5,5,-3) Q^T
    Q, _ = np.linalg.qr(rng.standard_normal((10, 10)))
    lam = np.array([1, 1, 1, 2, 2, 5, 5, 5, 5, -3.0])
    A = Q @ np.diag(lam) @ Q.T
    cases.append(eigh_case("degenerate10", (A + A.T) / 2))
    cases.append(eigh_case("diag_degenerate", np.diag([2.0, 2.0, 2.0, 1.0, 1.0])))
    cases.append(eigh_case("identity4", np.eye(4)))
    # near-singular positive definite
    Q, _ = np.linalg.qr(rng.standard_normal((20, 20)))
    A = Q @ np.diag(np.geomspace(1e-3, 3.0, 20)) @ Q.T
    cases.append(eigh_case("nearsingular20", (A + A.T) / 2, orth=True))
    mols = load()
    for cname in ("butadiene", "michael_ts"):
        mol = Molecule.from_json(mols[cname])
        with basis.using("GFN2-xTB"):
            S = integrals.overlap(mol.numbers, mol.coords)
        S = (S + S.T) / 2
        cases.append(eigh_case(f"overlap_{cname}", S, orth=True))
    return cases


def field(shape, fn, spacing):
    ax = [np.arange(s) * sp for s, sp in zip(shape, spacing)]
    X, Y, Z = np.meshgrid(*ax, indexing="ij")
    return fn(X, Y, Z).astype(np.float32)


def mesh_entry(label, vals, level, spacing, full=True):
    vals = np.ascontiguousarray(vals, dtype=np.float32)
    sp = (spacing,) * 3 if np.isscalar(spacing) else tuple(spacing)
    v, f, n, _ = marching_cubes(vals, level=level, spacing=sp, gradient_direction="ascent")
    d = {"label": label, "level": level, "spacing": list(sp), "shape": list(vals.shape),
         "n_vertices": len(v), "n_faces": len(f), "area": float(mesh_surface_area(v, f)),
         "values": b64(vals, "<f4")}
    if full:
        d.update(vertices=b64(v, "<f4"), faces=b64(f, "<u4"), normals=b64(n, "<f4"))
    return d


def make_marching():
    out = []
    sph = field((40, 40, 40), lambda x, y, z: np.exp(-((x - 1.9) ** 2 + (y - 1.95) ** 2 + (z - 2.0) ** 2) / 0.5), (0.1,) * 3)
    out.append(mesh_entry("sphere40", sph, 0.3, 0.1))
    # two lobes of opposite sign on an anisotropic grid
    sh = (33, 41, 27)
    sp = (0.25, 0.2, 0.3)
    two = field(sh, lambda x, y, z: np.exp(-((x - 3) ** 2 + (y - 4) ** 2 + (z - 4) ** 2) / 1.5)
                - np.exp(-((x - 5.2) ** 2 + (y - 4.3) ** 2 + (z - 4) ** 2) / 1.2), sp)
    out.append(mesh_entry("twolobe_pos", two, 0.05, sp))
    out.append(mesh_entry("twolobe_neg", -two, 0.05, sp))
    # real orbital: butadiene HOMO, GFN2, exactly as live.isosurfaces
    mol = Molecule.from_json(load()["butadiene"])
    r = tb.singlepoint(mol, "GFN2-xTB")
    c = np.array(r.coefficients[:, r.homo], dtype=float)
    if c[np.argmax(np.abs(c))] < 0:
        c = -c
    with basis.using("GFN2-xTB"):
        grid = basis.Grid.around(mol.coords, pad=5.0, spacing=0.3, max_points=72)
        vals = basis.mo_on_grid_fast(mol.numbers, mol.coords, c, grid)
    vals = np.asarray(vals, dtype=np.float32)
    out.append(mesh_entry("homo_pos", vals, 0.05, grid.spacing))
    out.append(mesh_entry("homo_neg", -vals, 0.05, grid.spacing))
    # share the (large) orbital field between the two entries
    out[-1]["values"] = None
    out[-1]["values_of"] = "homo_pos"
    out[-1]["negate"] = True
    out[-2]["homo"] = int(r.homo)
    return out


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "eigh.json").write_text(json.dumps(make_eigh(), separators=(",", ":")))
    (OUT / "marching.json").write_text(json.dumps(make_marching(), separators=(",", ":")))
    for p in OUT.glob("*.json"):
        print(p, p.stat().st_size)
