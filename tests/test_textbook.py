"""The textbook drawing carries no geometry: rotating/translating the reference changes nothing."""
import dataclasses
import importlib.util
import json
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
REFS = ROOT / "data/ts20/refs.json"
LABEL = "07-pgd2__TS-2-anti-anti"

pytest.importorskip("tblite")
pytest.importorskip("rdkit")


def _tb():
    spec = importlib.util.spec_from_file_location("textbook", ROOT / "benchmarks/ts20/textbook.py")
    mod = importlib.util.module_from_spec(spec)
    sys.modules["textbook"] = mod  # dataclasses resolve annotations through sys.modules
    spec.loader.exec_module(mod)
    return mod


@pytest.mark.skipif(not REFS.exists(), reason="ts20 references not built")
def test_drawing_has_no_coordinates_and_is_rotation_invariant():
    tb = _tb()
    ref = json.loads(REFS.read_text())[LABEL]
    m = tb.ref_molecule(ref, REFS.parent)
    d1 = tb.draw(m, ref["pairs"])
    names = {f.name for f in dataclasses.fields(d1)}
    assert not names & {"coords", "x", "xyz", "positions"}
    q, _ = np.linalg.qr(np.random.default_rng(1).normal(size=(3, 3)))
    if np.linalg.det(q) < 0:
        q[:, 0] *= -1
    m2 = m.copy()
    m2.coords = m.coords @ q.T + np.array([3.0, -7.0, 1.5])
    d2 = tb.draw(m2, ref["pairs"])
    assert d1 == d2
    assert d1.face  # the forming C-C centre carries a face label
    # same drawing -> same embedded candidates (the engine input is the drawing alone)
    a = tb._candidates(d1, 4, 7)[0][0]
    b = tb._candidates(d2, 4, 7)[0][0]
    assert np.allclose(a, b)
