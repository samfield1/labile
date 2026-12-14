"""xtb driver.

GFN2-xTB is the "fast enough to use during a group meeting" tier: seconds for a drug-sized
molecule on a laptop, and it emits everything this project needs in one call. Energies are
semiempirical, so treat them as a screen, not as a number to publish.

Everything runs in a per-call directory under `runs/` so that parallel calls cannot clobber each
other's restart files, which is xtb's classic failure mode.
"""

from __future__ import annotations

import re
import shutil
import subprocess
import uuid
from dataclasses import dataclass
from pathlib import Path

from labile.bonds import BondTable

HARTREE_TO_KCAL = 627.5094740631

ENERGY_RE = re.compile(r"TOTAL ENERGY\s+(-?\d+\.\d+)\s+Eh")
GAP_RE = re.compile(r"HOMO-LUMO GAP\s+(-?\d+\.\d+)\s+eV")


class XtbNotFound(RuntimeError):
    pass


class XtbFailed(RuntimeError):
    pass


@dataclass(slots=True)
class XtbResult:
    """One xtb calculation."""

    energy_hartree: float
    gap_ev: float | None
    geometry: Path
    bonds: BondTable
    molden: Path | None
    workdir: Path
    stdout: str

    def relative_to(self, other: XtbResult) -> float:
        """kcal/mol relative to another result. Only meaningful at the same level of theory."""
        return (self.energy_hartree - other.energy_hartree) * HARTREE_TO_KCAL


def _require_xtb() -> str:
    path = shutil.which("xtb")
    if path is None:
        raise XtbNotFound(
            "xtb is not on PATH. It is the default engine for this project: "
            "https://github.com/grimme-lab/xtb"
        )
    return path


def run(
    xyz: str | Path,
    *,
    charge: int = 0,
    uhf: int = 0,
    optimize: bool = True,
    solvent: str | None = None,
    gfn: int = 2,
    molden: bool = True,
    root: str | Path = "runs",
    timeout: int = 1800,
) -> XtbResult:
    """Run xtb on an xyz file and collect energy, bond orders and orbitals.

    Args:
        xyz: input geometry.
        charge: total charge. Getting this wrong is the most common silent error in the whole
            pipeline, so it is explicit rather than guessed.
        uhf: number of unpaired electrons.
        optimize: optimize the geometry. False gives a single point, which is what you want when
            scoring frames of someone else's path.
        solvent: ALPB solvent name, for example "thf" or "dmso". None means gas phase.
        gfn: 0, 1 or 2. 2 is the default and the one the bond orders were calibrated against.
        molden: write MO coefficients. Needed by the orbital viewer, costs almost nothing.
        root: parent directory for per-call work directories.
        timeout: seconds before the call is abandoned.
    """
    exe = _require_xtb()
    src = Path(xyz).resolve()
    work = Path(root).resolve() / f"{src.stem}-{uuid.uuid4().hex[:8]}"
    work.mkdir(parents=True, exist_ok=True)
    shutil.copy(src, work / "input.xyz")

    cmd = [exe, "input.xyz", "--gfn", str(gfn), "--chrg", str(charge), "--uhf", str(uhf), "--wbo"]
    if optimize:
        cmd.append("--opt")
    if molden:
        cmd.append("--molden")
    if solvent:
        cmd += ["--alpb", solvent]

    proc = subprocess.run(
        cmd, cwd=work, capture_output=True, text=True, timeout=timeout, check=False
    )
    out = proc.stdout + proc.stderr
    (work / "xtb.out").write_text(out)
    if proc.returncode != 0:
        tail = "\n".join(out.splitlines()[-20:])
        raise XtbFailed(f"xtb exited {proc.returncode} in {work}\n{tail}")

    energy_match = ENERGY_RE.search(out)
    if energy_match is None:
        raise XtbFailed(f"no total energy in {work / 'xtb.out'}")
    gap_match = GAP_RE.search(out)

    wbo = work / "wbo"
    geometry = work / "xtbopt.xyz" if optimize and (work / "xtbopt.xyz").exists() else work / "input.xyz"
    molden_path = work / "molden.input"

    return XtbResult(
        energy_hartree=float(energy_match.group(1)),
        gap_ev=float(gap_match.group(1)) if gap_match else None,
        geometry=geometry,
        bonds=BondTable.from_wbo(wbo) if wbo.exists() else BondTable(),
        molden=molden_path if molden_path.exists() else None,
        workdir=work,
        stdout=out,
    )
