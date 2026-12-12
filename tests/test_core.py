"""Tests. The xtb ones are skipped automatically when xtb is not installed."""

from __future__ import annotations

import shutil
from pathlib import Path

import pytest

from lobile import prep
from lobile.bonds import Bond, BondTable
from lobile.engines import xtb
from lobile.orbitals import OrbitalSet, follow, overlap_matrix, phase_align, track

HAS_XTB = shutil.which("xtb") is not None
needs_xtb = pytest.mark.skipif(not HAS_XTB, reason="xtb not installed")


# -- bonds, no engine needed ----------------------------------------------------


def test_partial_window():
    assert Bond(1, 2, 0.50).is_partial
    assert Bond(1, 2, 0.50).classify() == "partial"
    assert not Bond(1, 2, 1.02).is_partial
    assert Bond(1, 2, 1.02).classify() == "single"
    assert Bond(1, 2, 0.01).classify() == "none"


def test_deviation_is_distance_from_an_integer():
    assert Bond(1, 2, 1.4).deviation == pytest.approx(0.4)
    assert Bond(1, 2, 0.6).deviation == pytest.approx(0.4)


def test_wbo_round_trip(tmp_path: Path):
    wbo = tmp_path / "wbo"
    wbo.write_text("    1    2   1.00478\n    1    3   0.98824\n    2    9   0.42000\n")
    table = BondTable.from_wbo(wbo)
    assert len(table) == 3
    assert table.get(2, 1) == pytest.approx(1.00478)  # order of the pair must not matter
    assert [(b.i, b.j) for b in table.partial()] == [(2, 9)]


def test_changing_reads_the_reaction_coordinate(tmp_path: Path):
    before = tmp_path / "a"
    before.write_text("1 2 1.00\n3 4 0.05\n")
    after = tmp_path / "b"
    after.write_text("1 2 0.30\n3 4 0.80\n")
    moved = BondTable.from_wbo(before).changing(BondTable.from_wbo(after))
    assert moved[0][2] == pytest.approx(0.75, abs=0.01)  # 3-4 forming, biggest change
    assert (moved[0][0], moved[0][1]) == (3, 4)
    breaking = [m for m in moved if m[2] < 0]
    assert (breaking[0][0], breaking[0][1]) == (1, 2)


# -- prep -----------------------------------------------------------------------


def test_prep_from_smiles_sets_charge(tmp_path: Path):
    p = prep.from_smiles("CC(=O)[O-]", out=tmp_path / "acetate.xyz", n_confs=3)
    assert p.charge == -1
    assert p.xyz.exists()
    assert p.xyz.read_text().splitlines()[0].strip() == "7"  # C2H3O2- with explicit H


def test_prep_rejects_bad_smiles(tmp_path: Path):
    with pytest.raises(ValueError):
        prep.from_smiles("not a molecule", out=tmp_path / "x.xyz")


def test_from_image_is_honest_about_not_existing():
    with pytest.raises(NotImplementedError):
        prep.from_image("paper.png")


# -- orbitals -------------------------------------------------------------------

MOLDEN = """[Molden Format]
[MO]
 Sym= 1a
 Ene= -0.5
 Spin= Alpha
 Occup= 2.0
   1   0.70
   2   0.70
 Sym= 2a
 Ene= -0.3
 Spin= Alpha
 Occup= 2.0
   1   0.70
   2  -0.70
 Sym= 3a
 Ene=  0.1
 Spin= Alpha
 Occup= 0.0
   1   0.10
   2   0.99
"""


def test_molden_parse_and_frontier(tmp_path: Path):
    path = tmp_path / "molden.input"
    path.write_text(MOLDEN)
    orbs = OrbitalSet.from_molden(path)
    assert len(orbs) == 3
    assert orbs.homo_index == 1
    assert orbs.lumo_index == 2
    assert orbs.gap_ev == pytest.approx(0.4 * 27.211386245988, rel=1e-6)
    frontier = orbs.frontier(depth=2)
    assert set(frontier) == {"HOMO", "HOMO-1", "LUMO"}


def test_phase_align_flips_a_negated_orbital(tmp_path: Path):
    path = tmp_path / "m.input"
    path.write_text(MOLDEN)
    orbs = OrbitalSet.from_molden(path)
    homo = orbs.orbitals[1]
    flipped = OrbitalSet.from_molden(path).orbitals[1]
    flipped.coefficients = -flipped.coefficients
    fixed = phase_align(homo, flipped)
    assert float(homo.coefficients @ fixed.coefficients) > 0


def test_tracking_follows_the_orbital_not_the_index(tmp_path: Path):
    """Two frames whose orbitals 1 and 2 have swapped eigenvalue order."""
    a_path, b_path = tmp_path / "a.input", tmp_path / "b.input"
    a_path.write_text(MOLDEN)
    b_path.write_text(
        MOLDEN.replace(" Ene= -0.3", " Ene= -0.55")  # 2a drops below 1a
    )
    a, b = OrbitalSet.from_molden(a_path), OrbitalSet.from_molden(b_path)

    matrix = overlap_matrix(a, b)
    assert matrix.shape == (3, 3)

    matched, score = track(a, b, 1)
    assert matched == 1  # same coefficients, so still orbital 1 by overlap
    # unchanged coefficients give exactly 1: overlap_matrix is a normalised cosine since the
    # overnight build (the raw dot product was 0.98 here only because the fixture is unnormalised)
    assert score == pytest.approx(1.0, abs=1e-9)

    path = follow([a, b], 1)
    assert path[0] == (1, 1.0)
    assert len(path) == 2


# -- engine ---------------------------------------------------------------------

METHANOL = """6

C   0.0000   0.0000   0.0000
O   1.4000   0.0000   0.0000
H  -0.4000   1.0000   0.0000
H  -0.4000  -0.5000   0.9000
H  -0.4000  -0.5000  -0.9000
H   1.7000   0.9000   0.0000
"""


@needs_xtb
def test_xtb_end_to_end(tmp_path: Path):
    xyz = tmp_path / "methanol.xyz"
    xyz.write_text(METHANOL)
    result = xtb.run(xyz, root=tmp_path / "runs")

    assert -9.0 < result.energy_hartree < -7.0
    assert result.gap_ev and result.gap_ev > 5.0
    assert len(result.bonds) >= 5
    assert result.bonds.get(1, 2) == pytest.approx(1.0, abs=0.2)  # C-O single
    assert result.bonds.partial() == []  # a closed shell alcohol has none

    assert result.molden is not None
    orbs = OrbitalSet.from_molden(result.molden)
    assert orbs.gap_ev == pytest.approx(result.gap_ev, abs=0.5)


@needs_xtb
def test_relative_energies_are_in_kcal(tmp_path: Path):
    xyz = tmp_path / "m.xyz"
    xyz.write_text(METHANOL)
    a = xtb.run(xyz, root=tmp_path / "runs", molden=False)
    b = xtb.run(xyz, root=tmp_path / "runs", molden=False, optimize=False)
    assert b.relative_to(a) > 0  # unoptimized input is above the minimum
