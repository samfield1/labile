"""Goldens for engine/basis.ts and engine/molden.ts (Python reference: labile.basis).

Run: uv run python tools/goldens/basis.py   (repo root; needs tblite via labile.engines.tb)
Writes tests/goldens/basis/{shells,ao_values,grids,mo_<case>_<method>,molden_<case>_<method>}.json.
Large arrays are base64 little-endian float32/float64. The basis cache is redirected to a temp dir
so the live server's ~/.cache/labile is never touched.
"""
import base64
import json
import sys
import tempfile
from pathlib import Path

import numpy as np

from labile import basis

basis.CACHE_DIR = Path(tempfile.mkdtemp(prefix="labile-basis-gold-"))  # before shells load

sys.path.insert(0, str(Path(__file__).parent))
from cases import ROOT, load  # noqa: E402

from labile.engines import tb  # noqa: E402
from labile.molecule import Molecule  # noqa: E402

OUT = ROOT / "tests" / "goldens" / "basis"
OUT.mkdir(parents=True, exist_ok=True)
METHOD = {1: "GFN1-xTB", 2: "GFN2-xTB"}


def b64(a, dt):
    return base64.b64encode(np.ascontiguousarray(a).astype(dt).tobytes()).decode()


def dump(name, obj):
    p = OUT / f"{name}.json"
    p.write_text(json.dumps(obj, separators=(",", ":")))
    print(f"{name}: {p.stat().st_size / 1e3:.0f} kB")


mols = {k: Molecule.from_json(v) for k, v in load().items()}


def make_shells():
    out = {}
    for lv in (1, 2):
        for z in (1, 6, 7, 8, 16, 17, 26, 35, 53):
            out[f"{lv}:{z}"] = [[s.l, s.exps.tolist(), s.coefs.tolist()] for s in basis.shells_for(z, lv)]
    dump("shells", out)


def make_ao_values():
    rng = np.random.default_rng(20261214)
    out = {}
    for cname in ("formamide", "da_endo_ts"):
        mol = mols[cname]
        c = mol.coords * basis.ANGSTROM_TO_BOHR
        pts = c[rng.integers(0, len(c), 50)] + rng.normal(0, 1.8, (50, 3))
        for lv in (1, 2):
            tok = basis._LEVEL.set(lv)
            try:
                v = basis.ao_values(mol.numbers, mol.coords, pts)
            finally:
                basis._LEVEL.reset(tok)
            out[f"{cname}:{lv}"] = {"points": pts.ravel().tolist(), "nao": v.shape[1],
                                    "values": b64(v, "<f8")}
    dump("ao_values", out)


def make_grids():
    out = {}
    for name, m in mols.items():
        d = {}
        for tag, kw in (("default", {}), ("live", {"pad": 5.0, "max_points": 72})):
            g = basis.Grid.around(m.coords, **kw)
            d[tag] = {"origin": g.origin.tolist(), "spacing": g.spacing, "shape": list(g.shape)}
        out[name] = d
    dump("grids", out)


def homo(occ):
    return int(np.nonzero(np.asarray(occ) > 0.5)[0].max())


def make_mo(cname, lv):
    mol = mols[cname]
    method = METHOD[lv]
    basis.use(method)
    r = tb.singlepoint(mol, method)
    h = homo(r.occupations)
    c = np.asarray(r.coefficients)[:, h].copy()
    g = basis.Grid.around(mol.coords, pad=3.0, spacing=0.5, max_points=90)
    dense = basis.mo_on_grid(mol.numbers, mol.coords, c, g)
    fast = basis.mo_on_grid_fast(mol.numbers, mol.coords, c, g)
    A = basis.ao_matrix(mol.numbers, mol.coords, g)
    ac = A @ c.astype(np.float32)
    dump(f"mo_{cname}_gfn{lv}", {
        "case": cname, "level": lv, "method": method, "homo": h, "c": c.tolist(),
        "grid": {"origin": g.origin.tolist(), "spacing": g.spacing, "shape": list(g.shape)},
        "dense": b64(dense, "<f8"), "fast": b64(fast, "<f8"), "ac": b64(ac, "<f4"),
        "A": {"nrows": int(A.shape[0]), "ncols": int(A.shape[1]), "nnz": int(A.nnz),
              "rowsum": b64(np.asarray(A.sum(axis=1)).ravel(), "<f8")},
    })


def make_molden(cname, lv):
    mol = mols[cname]
    method = METHOD[lv]
    basis.use(method)
    r = tb.singlepoint(mol, method)
    p = OUT / "_tmp.molden"
    basis.write_molden(p, mol.numbers, mol.coords, r.coefficients, r.orbital_energies, r.occupations,
                       title="labile")
    text = p.read_text()
    p.unlink()
    dump(f"molden_{cname}_gfn{lv}", {
        "case": cname, "level": lv, "nao": int(r.coefficients.shape[0]), "nmo": int(r.coefficients.shape[1]),
        "C": b64(r.coefficients, "<f8"), "energies": np.asarray(r.orbital_energies).tolist(),
        "occupations": np.asarray(r.occupations).tolist(), "text": text,
    })


if __name__ == "__main__":
    make_shells()
    make_ao_values()
    make_grids()
    for cname, lv in (("water", 2), ("butadiene", 1), ("butadiene", 2)):
        make_mo(cname, lv)
    for cname, lv in (("formamide", 1), ("formamide", 2), ("da_endo_ts", 2)):
        make_molden(cname, lv)
