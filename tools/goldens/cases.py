"""The shared golden test set. Every generator in tools/goldens reads molecules from here so all
modules are tested on the same structures.

`python tools/goldens/cases.py` (re)writes tests/goldens/cases.json with frozen coordinates. Run it
once; the other generators and the vitest suites read the JSON, never re-embed.

Cases: small closed-shell (water, butadiene, formamide), charged (methylammonium, +1), open-shell
(allyl radical, doublet), and the two bundled examples (published reactions): Diels-Alder endo
TS (18 atoms, 2 partial bonds) and domino Michael kinetic TS (37 atoms, 1 partial bond), plus the
DA reactant complex.
"""
import json
from pathlib import Path

from labile.molecule import from_smiles

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "tests" / "goldens" / "cases.json"
EXAMPLES = ROOT / "src" / "labile" / "web" / "examples"


def load() -> dict:
    return json.loads(OUT.read_text())


def _example(file: str, role: str) -> dict:
    d = json.loads((EXAMPLES / file).read_text())
    e = next(e for e in d["entries"] if e["role"] == role)
    return e["molecule"]


def build() -> dict:
    out = {}
    for name, smi, charge, mult in [("water", "O", 0, 1), ("butadiene", "C=CC=C", 0, 1),
                                    ("formamide", "NC=O", 0, 1), ("methylammonium", "C[NH3+]", 1, 1),
                                    ("allyl", "[CH2]C=C", 0, 2)]:
        m = from_smiles(smi)
        assert m.charge == charge and m.mult == mult, (name, m.charge, m.mult)
        d = m.to_json()
        d["title"] = name
        out[name] = d
    out["da_endo_ts"] = _example("diels_alder.json", "ts_endo")
    out["da_reactants"] = _example("diels_alder.json", "sm")
    out["michael_ts"] = _example("domino_michael.json", "ts_kinetic")
    return out


if __name__ == "__main__":
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(build(), indent=1))
    print(f"wrote {OUT}")
