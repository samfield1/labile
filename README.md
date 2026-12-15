<p align="center"><img src="logo.png" alt="labile logo: a pi bond made of two Scripps marks on an alkene" width="320"></p>

# labile

> **Hackathon judges and evaluators: start with [`docs/SUBMISSION.md`](docs/SUBMISSION.md).**
> It is the complete write-up for the Scripps AI × Science Hackathon, organised by the three
> judging criteria: the research question, the gap, the method, the results with statistics,
> rigour, and limits. Supporting documents:
> [`docs/PRIOR-ART.md`](docs/PRIOR-ART.md) (prior-art analysis with our own measurements) and
> [`benchmarks/ts20/RESULTS.md`](https://github.com/samfield1/labile/blob/desktop/benchmarks/ts20/RESULTS.md) (on the `desktop` branch) (every number, generated from raw
> results).
>
> **Run it:** https://samfield1.github.io/labile/ (the whole app runs in your browser).
> **Talk slides:** https://samfield1.github.io/labile/talk/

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
in [`benchmarks/ts20/RESULTS.md`](https://github.com/samfield1/labile/blob/desktop/benchmarks/ts20/RESULTS.md) (on the `desktop` branch).

![Scoreboard: did each energy on labile's structure pick the winning diastereomer](figures/ts20_pairs.png)

## Read next

| document | for |
|---|---|
| [`docs/SUBMISSION.md`](docs/SUBMISSION.md) | The project write-up: question, gap, method, results, rigour, limits |
| [`docs/PRIOR-ART.md`](docs/PRIOR-ART.md) | What exists, what we measured of it, and where the gap is |
| [`docs/PRESENTATION.md`](docs/PRESENTATION.md) | Talk outline, demo script, Q&A prep |
| [`benchmarks/ts20/RESULTS.md`](https://github.com/samfield1/labile/blob/desktop/benchmarks/ts20/RESULTS.md) (on the `desktop` branch) | Every table and number from the benchmark, generated from the raw results |
| [`docs/GAP-EVIDENCE.md`](docs/GAP-EVIDENCE.md) | Every prior-art evaluation and every failure, logged as it happened |

## Run it

Open https://samfield1.github.io/labile/. Everything runs in the browser: GFN1/GFN2-xTB through
tblite compiled to WebAssembly, RDKit (ETKDG, MMFF94) compiled to WebAssembly, orbitals and
isosurfaces in TypeScript. Nothing is sent to a server, so unpublished structures stay on your
machine.

Locally:

```bash
npm ci
npm run dev        # http://localhost:8790/labile/
npm test           # vitest: every engine module against goldens from the Python reference
npm run build      # static site in dist/ (base path /labile/; LABILE_BASE=/ for a root host)
```

1. **File > Examples** loads the bundled Diels–Alder and domino Michael examples (published
   reactions). Draw or edit with the Structure tools; partial bonds are drawn dotted.
2. **GFN TS** (key `T`): GFN1-xTB relax with every partial bond held at its calibrated TS length,
   then a GFN2-xTB single point, which is exactly the benchmark protocol.
   **Minimize** (key `M`): the partial-bond force field (MMFF94 plus half-bond terms), a TS-shaped
   structure in well under a second, with no quantum chemistry.
3. **Orbitals**: frontier orbitals tracked by maximum overlap across edits, intrinsic bond
   orbitals, bonding/antibonding pairs and an NBO-style E(2) proxy, all on the xTB wavefunction.
4. **Save** writes ORCA or Gaussian inputs (and xyz) for the DFT step.

The Python desktop version (server, command line, the ts20 benchmark and its data) is parked on
branch `desktop`, tag `desktop-2026-12-14`. It is the numerical reference for the browser engine.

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
| `app/src/engine/` | the compute engine (runs in Web Workers): tblite single points and GFN TS, restrained L-BFGS, Minimize, SMILES/file prep, AO basis and grids, Obara–Saika overlaps, IBOs and E(2), tracked orbital session, marching cubes, endpoint handlers |
| `app/src/ui/` | the editor (three.js) |
| `app/src/api.ts`, `app/src/worker/` | the seam between UI and engine: two module workers |
| `app/src/vendor/` | tblite 0.8 and RDKit 2026.09.3 WebAssembly builds |
| `app/src/data/` | GFN1/GFN2 basis sets for H–Rn, TS length table |
| `tests/` | vitest suites and golden fixtures; `tests/e2e/smoke.mjs` drives the built app in chromium |
| `tools/goldens/` | golden generators (Python, run against the `desktop` branch) |
| `tools/wasm/`, `tools/rdkit-wasm/` | how the two WebAssembly modules are built (on EC2) |
| `docs/TS-REWRITE.md` | the rewrite plan, decisions and deliberate deviations from the Python |
| `talk/` | the hackathon talk, served at /labile/talk/ |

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
