<p align="center"><img src="logo.png" alt="labile logo: a pi bond made of two Scripps marks on an alkene" width="320"></p>

# labile

> **Hackathon judges and evaluators: start with [`docs/SUBMISSION.md`](docs/SUBMISSION.md).**
> It is the complete write-up for the Scripps AI × Science Hackathon, organised by the three
> judging criteria: the research question, the gap, the method, the results with statistics,
> rigour, and limits. Supporting documents:
> [`docs/PRIOR-ART.md`](docs/PRIOR-ART.md) (prior-art analysis with our own measurements) and
> [`benchmarks/ts20/RESULTS.md`](benchmarks/ts20/RESULTS.md) (every number, generated from raw
> results).
>
> **Talk slides:** https://samfield1.github.io/labile/

*labile*: bonds that are neither there nor not there.

labile is a 3D molecular editor where a bond order is a float. You draw a transition state the way
it appears in a mechanism scheme, with forming and breaking bonds as half bonds, and one button
turns it into a 3D structure and an energy in seconds.

## The result

labile was tested on **87 published DFT transition states**. 59 of them come from **12 total
syntheses published in 2025–26**, out of 20 collected; the set was fixed before any result (not chosen for
how well labile did on them). Those papers contain **12 pairs of competing diastereomeric
transition states**, from 8 papers, and in each pair experiment says which product wins.

For each TS, labile builds a **restrained minimum** (GFN1-xTB, half bonds held at calibrated
lengths, about 3 s). It is not a saddle point. We asked one question per pair: **does the energy
pick the product that experiment says wins?** Pairs predicted right out of 12, with the
one-sided sign test against coin flipping:

| energy on labile's GFN1-xTB structure | right winner | one-sided sign test |
|---|---|---|
| GFN2-xTB single point (instant) | **10/12** | p = 0.02 |
| r2SCAN-3c DFT single point (~1.5 min) | **12/12** | **p = 0.0002** |

- One DFT single point on labile's structure gets **all 12**: 1 chance in 4,096 by luck.
- The restrained structure sits **0.08 Å** from the published saddle on the reacting atoms
  (median, n = 85).
- Magnitudes agree as well (MAE 1.5 kcal/mol at r2SCAN-3c on both structures). The parity plot is
  `figures/ts20_pairs_parity.png`.

These are **DFT-ready transition state structures in seconds**: a 2D drawing in, and a structure
out that a DFT single point turns into the right selectivity call.

Scope: the structures start from the authors' conformer. This project tests the ladder of theory
(how cheap can the TS structure be before the answer changes), not conformer search. From a
drawing with no 3D input, conformer choice is the remaining gap, and it is measured and reported
in [`benchmarks/ts20/RESULTS.md`](benchmarks/ts20/RESULTS.md).

![Scoreboard: did each energy on labile's structure pick the winning diastereomer](figures/ts20_pairs.png)

## Read next

| document | for |
|---|---|
| [`docs/SUBMISSION.md`](docs/SUBMISSION.md) | The project write-up: question, gap, method, results, rigour, limits |
| [`docs/PRIOR-ART.md`](docs/PRIOR-ART.md) | What exists, what we measured of it, and where the gap is |
| [`docs/PRESENTATION.md`](docs/PRESENTATION.md) | Talk outline, demo script, Q&A prep |
| [`benchmarks/ts20/RESULTS.md`](benchmarks/ts20/RESULTS.md) | Every table and number from the benchmark, generated from the raw results |
| [`docs/GAP-EVIDENCE.md`](docs/GAP-EVIDENCE.md) | Every prior-art evaluation and every failure, logged as it happened |

## Run the demo

```bash
uv sync
uv run labile serve          # opens http://127.0.0.1:8771
```

1. Open **Files & examples** and pick a transition state from the **TS benchmark** groups. Pair
   members are listed first, tagged "(pair N major/minor)". The paper's reaction class and a DOI
   link appear under the picker.
2. Press **GFN TS** (key `T`): this runs the GFN1-xTB restrained relax with calibrated half bonds,
   then a GFN2-xTB single point, which is exactly the benchmark protocol.
   **Minimize** (key `M`) is the partial-bond force field: a TS-shaped structure in under a
   second, with no quantum chemistry.
3. Press **Store as major**, load the other member of the pair, press GFN TS, then **Store as
   minor**. The box shows ΔE = E(minor) − E(major) in kcal/mol, whether the sign is right, and
   the published ΔΔG‡ and experimental ratio.

The `demo` branch shows only these two buttons. The full editor, with tracked frontier orbitals,
reaction paths, frequencies, scans and restraints, is on `overnight-viewer`.

Requires `xtb` on PATH for the command-line tools. The editor uses tblite in-process.

## Command line

```bash
labile energy "CC(=O)OC"                 # SMILES in, optimized energy and partial bonds out
labile energy drawn.cdxml --solvent thf
labile bonds ts.xyz                      # partial bond table (Wiberg orders as floats)
labile compare reactant.xyz product.xyz  # which bonds form and break
labile orbitals ts.xyz --depth 3         # tracked frontier orbitals
```

## Design commitments

1. **A bond order is a float.** There is no integer bond type anywhere in the code. A transition
   state is a bond at 0.42 and another at 0.61, and that pair *is* the step.
2. **Orbitals are tracked, not indexed.** "HOMO" is a position in a sorted list, and it changes
   hands at avoided crossings. labile follows orbitals by maximum overlap and pins their phase.
3. **Preparation is the product.** The quantum chemistry takes seconds. The half hour goes to
   drawing the molecule and getting the charge right. Charge is always explicit, never guessed.

## Repository map

| path | what |
|---|---|
| `src/labile/tsff.py` | partial-bond force field, TS minimize, spectator-topology guard |
| `src/labile/tsclean.py` | GFN1 restrained relax with calibrated half-bond lengths; Sella refinement |
| `src/labile/bonds.py` | float bond orders, partial-bond classification |
| `src/labile/embed.py`, `prep.py` | drawing / SMILES / CDXML → 3D with explicit charge and multiplicity |
| `src/labile/engines/` | tblite (in-process GFN1/GFN2) and the xtb driver |
| `src/labile/orbitals.py`, `basis.py` | Molden parsing, GTO evaluation, orbital tracking and phase |
| `src/labile/server.py`, `web/` | the browser editor (three.js) |
| `benchmarks/ts20/` | the 87-TS benchmark: SI extraction, drawings, engines, DFT single points, figures |
| `benchmarks/methods/` | prior-art evaluations (fast methods, ReaxFF, EVB/SEAM, Q2MM) |
| `data/ts20/` | reference TSs, competing pairs, paper metadata (DOIs) |
| `tests/` | 29 tests: `uv run pytest` |

## Honest limits

- **Electronic energies, gas phase, single points.** The published numbers are free energies in
  solvent. The structures were checked by DFT single points, not re-optimised to the saddle.
- **12 pairs is a small sample.** The p-values are one-sided sign tests against coin flipping.
  They say the signal is real; they do not give the error bars of a large benchmark.
- **The conformer comes from the authors.** From a drawing alone, the button gets 9/12 with a
  noisy MAE of 5 kcal/mol, because large flexible TSs land in other conformers.
- **The half-bond lengths are a calibration**, fitted on a training split of papers and reported
  on held-out papers.

## License

Copyright (C) 2026 Samuel Mansfield. labile is free software under the GNU Affero General Public
License v3.0 or later; see [`LICENSE`](LICENSE). If you run a modified version as a network
service, the AGPL requires you to offer its users the source.
