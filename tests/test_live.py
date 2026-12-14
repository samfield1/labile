"""Tests for the real-time layer: tblite engine, basis/grid, restraints, quick clean, server."""
import numpy as np
import pytest

from labile import basis, live, tsclean
from labile.assemble import assemble
from labile.molecule import Molecule, from_smiles

FORMAMIDE = """6
formamide
C  0.000  0.420  0.000
O  1.200  0.600  0.100
N -0.900  1.400 -0.100
H -0.400 -0.600  0.050
H -0.600  2.350  0.000
H -1.900  1.200  0.000
"""
H2S = "3\n\nS 0 0 0\nH 1.3 0.2 0\nH -0.3 1.3 0.1\n"


@pytest.mark.parametrize("xyz", [FORMAMIDE, H2S])
def test_mos_orthonormal_on_grid(xyz):
    """C^T S C = 1 with S from our real-space AOs: the basis and AO order match tblite (s, p, d)."""
    from labile.engines import tb

    m = Molecule.from_xyz(xyz)
    r = tb.singlepoint(m)
    g = basis.Grid.around(m.coords, pad=6.0, spacing=0.14, max_points=160)
    A = basis.ao_values(m.numbers, m.coords, g.points())
    S = A.T @ A * g.spacing**3
    M = r.coefficients.T @ S @ r.coefficients
    assert np.allclose(M, np.eye(M.shape[0]), atol=0.02)


def test_fast_grid_matches_reference():
    from labile.engines import tb

    m = Molecule.from_xyz(FORMAMIDE)
    r = tb.singlepoint(m)
    g = basis.Grid.around(m.coords, spacing=0.3)
    c = r.coefficients[:, r.homo]
    assert np.abs(basis.mo_on_grid(m.numbers, m.coords, c, g)
                  - basis.mo_on_grid_fast(m.numbers, m.coords, c, g)).max() < 1e-4


def test_restraint_forces_match_finite_difference():
    rng = np.random.default_rng(0)
    x = rng.normal(size=(5, 3))
    for r in [tsclean.Restraint("distance", (0, 1), 1.3, 3.0),
              tsclean.Restraint("angle", (0, 1, 2), 100, 2.0),
              tsclean.Restraint("dihedral", (0, 1, 2, 3), 40, 2.0)]:
        _, f = tsclean.restraint_energy_forces([r], x)
        num = np.zeros_like(x)
        for a in range(5):
            for d in range(3):
                xp, xm = x.copy(), x.copy()
                xp[a, d] += 1e-5
                xm[a, d] -= 1e-5
                num[a, d] = -(tsclean.restraint_energy_forces([r], xp)[0]
                              - tsclean.restraint_energy_forces([r], xm)[0]) / 2e-5
        assert np.abs(num - f).max() < 1e-6, r.kind


def test_pauling_round_trip_and_integer_lengths():
    for o in (0.1, 0.3, 0.5, 1.0, 2.0):
        d = tsclean.pauling_distance(6, 6, o)
        assert abs(tsclean.pauling_order(6, 6, d, c=tsclean.PAULING_C_INTEGER if o >= 0.85 else None) - o) < 1e-9
    assert abs(tsclean.pauling_distance(6, 6, 2.0) - 1.29) < 0.05  # C=C
    assert abs(tsclean.pauling_distance(6, 6, 1.0) - 1.50) < 0.01


def test_water_frequencies():
    w = Molecule.from_xyz("3\n\nO 0 0 0\nH 0.96 0 0\nH -0.24 0.93 0\n")
    r = tsclean.relax(w)
    f = tsclean.frequencies(r.mol)
    assert f.n_imaginary == 0 and len(f.wavenumbers) == 3
    assert 1400 < f.wavenumbers[0] < 1700 and 3400 < f.wavenumbers[-1] < 3900


def test_diels_alder_auto_ts():
    """Butadiene + ethylene, partial bonds at 0.3, s-trans start: one imaginary mode, synchronous."""
    m = from_smiles("C=CC=C.C=C")
    m.set_bond(0, 4, 0.3)
    m.set_bond(3, 5, 0.3)
    ts = tsclean.auto_ts(m)
    f = tsclean.frequencies(ts.mol)
    d1 = np.linalg.norm(ts.mol.coords[0] - ts.mol.coords[4])
    d2 = np.linalg.norm(ts.mol.coords[3] - ts.mol.coords[5])
    assert f.n_imaginary == 1
    assert 2.0 < d1 < 2.5 and abs(d1 - d2) < 0.05


def test_assemble_places_fragment_face_on():
    m = from_smiles("C=CC=C.C=C")
    m.set_bond(0, 4, 0.3)
    m.set_bond(3, 5, 0.3)
    a, log = assemble(m)
    assert "placed" in log[0]
    assert np.linalg.norm(a.coords[0] - a.coords[4]) < 3.0


def test_orbital_tracking_follows_identity():
    m = from_smiles("C=CC=C")
    s = live.Session()
    s.compute(m)
    t0 = s.resolve("HOMO")
    m2 = m.copy()
    m2.coords = m2.coords + np.random.default_rng(1).normal(scale=0.02, size=m2.coords.shape)
    s.compute(m2)
    t1 = s.resolve("HOMO")
    assert t1.overlap > 0.95 and t0.coeffs @ t1.coeffs > 0  # same orbital, same phase


def test_molecule_json_requires_charge():
    with pytest.raises(ValueError):
        Molecule.from_json({"atoms": [{"el": "H", "x": 0, "y": 0, "z": 0}], "bonds": []})


def test_server_endpoints():
    from fastapi.testclient import TestClient

    from labile.server import app

    c = TestClient(app)
    m = c.post("/api/smiles", json={"smiles": "C=C"}).json()
    assert len(m["atoms"]) == 6
    sp = c.post("/api/singlepoint", json={"molecule": m}).json()
    assert sp["method"] == "GFN1-xTB" and sp["homo"] == 5
    orb = c.post("/api/orbital", json={"molecule": m, "label": "HOMO"}).json()
    assert orb["positive"] and orb["negative"]
    frag = c.post("/api/fragment", json={"smiles": "[*]C(=O)OC"}).json()
    assert frag["molecule"]["atoms"][frag["dummy"]]["el"] == "H"
    molden = c.post("/api/export", json={"molecule": m, "fmt": "molden"}).text
    assert "[GTO]" in molden and "[MO]" in molden


def test_open_shell_wbo_symmetric():
    """tblite's open-shell bond orders arrive mis-shaped; the parsed matrix must be a proper
    symmetric Wiberg matrix (zero diagonal, C-H near 1) for a doublet."""
    import numpy as np

    from labile.engines import tb
    from labile.molecule import Molecule

    methyl = "4\n\nC 0 0 0\nH 1.08 0 0\nH -0.54 0.935 0\nH -0.54 -0.935 0\n"
    m = Molecule.from_xyz(methyl, charge=0, mult=2, perceive=False)
    w = tb.singlepoint(m, "GFN1-xTB").wbo
    assert np.allclose(w, w.T, atol=1e-8)
    assert np.abs(np.diag(w)).max() < 1e-8
    assert 0.8 < w[0, 1] < 1.1


def test_tsff_holds_half_bonds_at_ts_length():
    """Partial-bond FF: a drawn Diels-Alder TS relaxes with both forming bonds at the calibrated
    C-C TS length (~2.22 A) and no quantum chemistry."""
    import numpy as np

    from labile import tsff
    from labile.embed import ts_conformers
    from labile.molecule import Molecule

    # butadiene (0-3) + ethylene (4,5), hydrogens 6-15
    z = [6, 6, 6, 6, 6, 6] + [1] * 10
    bonds = {(0, 1): 1.5, (1, 2): 1.5, (2, 3): 1.5, (4, 5): 1.5, (0, 5): 0.5, (3, 4): 0.5,
             (0, 6): 1, (0, 7): 1, (1, 8): 1, (2, 9): 1, (3, 10): 1, (3, 11): 1,
             (4, 12): 1, (4, 13): 1, (5, 14): 1, (5, 15): 1}
    m = Molecule(np.array(z), np.zeros((16, 3)), bonds, 0, 1)
    t = {p: tsff.ts_length(6, 6) for p in [(0, 5), (3, 4)]}
    x0 = ts_conformers(m, t, n=1, keep_stereo=False)[0]
    x, info = tsff.minimize(m, x0, t)
    for (i, j), target in t.items():
        assert abs(np.linalg.norm(x[i] - x[j]) - target) < 0.08, info


def test_ts_minimize_closes_diels_alder_ring():
    """The button on a drawn butadiene + ethylene TS: s-cis, stacked diene (termini ~2.87 A at
    the DFT TS). Before the product-graph embedding the diene came out twisted at ~3.3-3.5 A."""
    import numpy as np

    from labile import tsff
    from labile.molecule import Molecule

    z = [6] * 6 + [1] * 10
    bonds = {(0, 1): 1.5, (1, 2): 1.5, (2, 3): 1.5, (4, 5): 1.5, (0, 5): 0.5, (3, 4): 0.5,
             (0, 6): 1, (0, 7): 1, (1, 8): 1, (2, 9): 1, (3, 10): 1, (3, 11): 1,
             (4, 12): 1, (4, 13): 1, (5, 14): 1, (5, 15): 1}
    m = Molecule(np.array(z), np.zeros((16, 3)), bonds, 0, 1)
    r = tsff.ts_minimize(m, n_conformers=10, polish=1)
    x = r["molecule"].coords
    assert np.linalg.norm(x[0] - x[3]) < 3.05
    for i, j in [(0, 5), (3, 4)]:
        assert abs(np.linalg.norm(x[i] - x[j]) - 2.22) < 0.1


def test_topology_guard_flags_new_and_broken_bonds():
    """The guard fires on an undrawn bond and on a stretched drawn bond, and ignores half bonds."""
    import numpy as np

    from labile import tsff

    # ethane-like C-C (drawn 1.0) plus a third carbon with a drawn half bond to C1
    z = [6, 6, 6]
    bonds = {(0, 1): 1.0, (1, 2): 0.5}
    x = np.array([[0, 0, 0], [1.53, 0, 0], [3.7, 0, 0]], float)
    assert tsff.topology_changed(z, bonds, x) == []
    x_new = x.copy()
    x_new[2] = [0.75, 1.3, 0]            # C2 now 1.5 A from C0: undrawn bond
    assert (0, 2, "+") in tsff.topology_changed(z, bonds, x_new)
    x_brk = x.copy()
    x_brk[1] = [2.6, 0, 0]               # drawn C0-C1 stretched to 2.6 A
    assert (0, 1, "-") in tsff.topology_changed(z, bonds, x_brk)
