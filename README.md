# lobile

**lobe** + **labile**. Orbital lobes, and bonds that are neither there nor not there.

A structure goes in. Seconds later you have an energy, a table of *partial* bond orders, and
frontier orbitals you can watch move. Built for the moment in group meeting when someone asks
"is that step even downhill" and the honest answer is currently "I'll run it tonight".

Three things it treats as first class, which the usual stack does not:

1. **Partial bonds.** A bond order is a float. A transition state is not made of single and
   double bonds, it is made of a bond at 0.42 and another at 0.61, and that pair *is* the step.
   `bonds.py` has no integer bond type anywhere in it.
2. **Live frontier orbitals.** HOMO, HOMO-1, LUMO, LUMO+1 along a path, with the phase pinned
   and the identity tracked by maximum overlap, so an avoided crossing shows up as a crossing
   rather than as a mislabelled frame.
3. **Preparation.** Getting from what a chemist has (a drawing, a SMILES, a figure in a PDF) to
   something an engine will accept, including the charge, which nothing carries reliably.

## Status

Working today: SMILES / mol / sdf / CDXML to 3D, GFN2-xTB energies and optimizations, Wiberg
bond orders with partial-bond classification, bond-order differencing between two geometries,
Molden parsing, frontier selection, phase alignment, and overlap tracking. 12 tests pass.

Not built: the viewer, transition state search, the IRC driver, and structure-from-image. See
the gaps section of `CLAUDE.md`.

## Install

```bash
uv sync
```

Needs [xtb](https://github.com/grimme-lab/xtb) on PATH (`crest` too, for conformers later).
Both are already installed on this machine.

## Use

```bash
lobile energy "CC(=O)OC"                 # SMILES in, optimized energy and partial bonds out
lobile energy drawn.cdxml --solvent thf
lobile energy mol.sdf --charge -1 --single-point
lobile bonds ts.xyz                      # the partial bond table
lobile compare reactant.xyz product.xyz  # which bonds are forming and breaking
lobile orbitals ts.xyz --depth 3         # frontier orbital table
```

```
$ lobile energy "CC(=O)OC"
prepared : prepared.xyz  charge +0  uhf 0  COC(C)=O
energy   : -17.619762 Eh
gap      : 5.19 eV
bonds    : 11 above the noise floor, 1 partial
```

As a library:

```python
from lobile import prep
from lobile.engines import xtb
from lobile.orbitals import OrbitalSet, follow

p = prep.from_smiles("C=CC=C", out="s/diene.xyz")
r = xtb.run(p.xyz, charge=p.charge)
print(r.energy_hartree, [str(b) for b in r.bonds.partial()])

orbs = OrbitalSet.from_molden(r.molden)
print(orbs.frontier(depth=2), orbs.gap_ev)
```

## Honest limits

- **GFN2 is a screen, not a result.** Semiempirical energies are for ranking and for deciding
  what deserves DFT. Do not put one in a paper.
- **Bond orders are method dependent.** A GFN2 Wiberg order is not comparable to a DFT one.
  Compare numbers computed the same way or do not compare them.
- **The partial window is a convention.** `PARTIAL_LO = 0.15` currently flags some 1,3
  interactions as partial bonds, which is a tuning question, not physics. Methyl acetate reports
  one.
- **Orbital tracking uses a proxy overlap.** The real quantity is `c_i^T S c_j`; this uses the
  identity for `S`, which assumes the basis functions did not move. Fine between adjacent IRC
  frames, not fine across a coarse scan. Fixing it means reading the `[GTO]` block and doing the
  two-centre integrals.
- **The conformer search is crude.** ETKDG plus MMFF ranking exists to hand xtb something
  reasonable. For a flexible molecule, run CREST, or this will quietly give you a mediocre one.

## Why this and not a transition state predictor

Because that race is already crowded. React-OT, Duan's MLIP benchmark work, Heid's barrier
prediction and Reiher's continual-learning reaction networks are all live, and none of them has
an interactive front end. The opening is the interaction and evaluation layer, not another
predictor. `~/hackathon-winter-2026/ideas/PRIOR-ART-REPORT.md` has the citations.
