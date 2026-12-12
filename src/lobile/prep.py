"""Structure preparation: get from whatever the chemist has to a geometry a calculation accepts.

This is the step that actually stops people from running a calculation during a group meeting.
The quantum chemistry is seconds; the half hour goes to drawing the molecule, guessing a
conformer, and getting the charge right.

Supported inputs today: SMILES, mol/sdf files, and ChemDraw CDXML. Scraping a structure out of a
paper image is the headline use case and is not implemented; see `from_image`.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem

RDLogger.DisableLog("rdApp.*")


@dataclass(slots=True)
class Prepared:
    """A geometry plus the two numbers every engine needs and no file format carries reliably."""

    xyz: Path
    charge: int
    uhf: int
    smiles: str
    n_conformers_tried: int

    def __str__(self) -> str:
        return f"{self.xyz.name}  charge {self.charge:+d}  uhf {self.uhf}  {self.smiles}"


def _formal_charge(mol: Chem.Mol) -> int:
    return Chem.GetFormalCharge(mol)


def _unpaired(mol: Chem.Mol) -> int:
    return sum(atom.GetNumRadicalElectrons() for atom in mol.GetAtoms())


def embed(
    mol: Chem.Mol,
    *,
    out: str | Path,
    n_confs: int = 20,
    seed: int = 0xC0FFEE,
    optimize: bool = True,
) -> Prepared:
    """Embed a molecule and write the lowest MMFF conformer as xyz.

    A short ETKDG search then MMFF ranking is deliberately crude. It exists to hand xtb something
    reasonable, not to solve the conformational problem. For a flexible molecule where the
    conformer matters, run CREST instead: this will quietly give you a mediocre one.
    """
    molh = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    params.pruneRmsThresh = 0.5
    ids = list(AllChem.EmbedMultipleConfs(molh, numConfs=n_confs, params=params))
    if not ids:
        raise ValueError("ETKDG could not embed this molecule")

    best_id = ids[0]
    if optimize:
        results = AllChem.MMFFOptimizeMoleculeConfs(molh, maxIters=500)
        converged_energies = [(e, cid) for cid, (ok, e) in zip(ids, results) if ok == 0]
        if converged_energies:
            best_id = min(converged_energies)[1]

    out_path = Path(out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    Chem.MolToXYZFile(molh, str(out_path), confId=best_id)

    return Prepared(
        xyz=out_path,
        charge=_formal_charge(molh),
        uhf=_unpaired(molh),
        smiles=Chem.MolToSmiles(mol),
        n_conformers_tried=len(ids),
    )


def from_smiles(smiles: str, *, out: str | Path, **kw) -> Prepared:
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"RDKit could not parse SMILES: {smiles!r}")
    return embed(mol, out=out, **kw)


def from_molfile(path: str | Path, *, out: str | Path, **kw) -> Prepared:
    """Read a mol or sdf. Keeps explicit charges and radicals, which SMILES round trips lose."""
    suppl = Chem.SDMolSupplier(str(path), removeHs=False, sanitize=True)
    mol = next((m for m in suppl if m is not None), None)
    if mol is None:
        mol = Chem.MolFromMolFile(str(path), removeHs=False)
    if mol is None:
        raise ValueError(f"RDKit could not read {path}")
    return embed(mol, out=out, **kw)


def from_cdxml(path: str | Path, *, out: str | Path, index: int = 0, **kw) -> Prepared:
    """Read a ChemDraw CDXML. This is the working path from a drawn structure today.

    Note that RDKit's CDXML reader can fail on contracted superatom labels, including the "Me"
    labels the Seiple lab style uses everywhere. If a fragment comes back missing, expand the
    labels in ChemDraw first.
    """
    mols = Chem.MolsFromCDXMLFile(str(path), sanitize=True, removeHs=False)
    mols = [m for m in mols if m is not None]
    if not mols:
        raise ValueError(f"no readable fragment in {path}")
    if index >= len(mols):
        raise IndexError(f"{path} has {len(mols)} fragments, asked for index {index}")
    return embed(mols[index], out=out, **kw)


def from_image(path: str | Path, **kw):
    """Snip a structure out of a paper and prepare it. NOT IMPLEMENTED.

    This is the headline workflow and the piece that would make the tool feel like magic in a
    demo. It needs an optical structure recognition model; the candidates worth evaluating are
    MolScribe, DECIMER, and the commercial ChemDraw structure-from-image.

    Until then the honest path from a paper is: redraw in ChemDraw, export CDXML, use
    `from_cdxml`. The `~/claude-lab/scripts/pdf2cdxml.py` toolkit converts vector figures in PDFs
    with exact geometry, which covers most ACS papers without any model at all.
    """
    raise NotImplementedError(
        "structure-from-image is not wired up yet; see the docstring for the path that works "
        "today (ChemDraw CDXML, or pdf2cdxml.py for vector figures)"
    )
