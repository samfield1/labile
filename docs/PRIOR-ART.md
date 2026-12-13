# Prior art: what exists, what we measured, where the gap is

The usual way to place a project is to list related work. We did that, and then **measured** the
nearest alternatives on our own data, because a citation that says a method exists does not say
whether it works on the problem. This document follows the order in which the analysis happened,
including the point where it changed the project.

Sources:

- `docs/ideas/PRIOR-ART-REPORT.md`: the literature sweep, made before building.
- `docs/GAP-EVIDENCE.md`: the measurements and failures, logged as they happened.
- `benchmarks/methods/RESULTS.md` and `benchmarks/ts20/RESULTS.md`: the raw tables.

---

## 1. The starting idea and the first correction

The original plan (Idea 1 in the team's ideas bag) was to **distil a fast ML transition-state
predictor** from a large set of DFT TSs and wrap it in a real-time viewer. The first prior-art
pass assumed the novelty was in the predictor, with the viewer as reusable plumbing.

**A deeper literature search reversed that.** The predictor space is a race with strong, recent,
well-cited entrants:

| work | what it does | why it matters |
|---|---|---|
| Duan … Kulik, *Nat. Mach. Intell.* **7**, 615 (2025), doi:10.1038/s42256-025-01010-0 | React-OT: optimal-transport TS generation | about 100 citations in 18 months |
| Zhao … Duan, *Adv. Sci.* **12**, e06240 (2025), doi:10.1002/advs.202506240 | MLIPs plus generative models for TS search, with a benchmark framework | the benchmark exists |
| Karwounopoulos … Heid, *Digital Discovery* **4**, 3208 (2025), doi:10.1039/d5dd00240k | graph-based barrier prediction with on-the-fly TS prediction | closest to the original pitch |
| Eckhoff & Reiher, *JCTC* **21**, 9641 (2025), doi:10.1021/acs.jctc.5c01127 | continual MLIPs for reaction-network exploration | automation is taken |
| Yang … Isayev, Roitberg, *Annu. Rev. Phys. Chem.* **75**, 371 (2024) | review of ML reactive potentials | the field already has a review |
| Transition1x, RGD1 | large public TS datasets | "nobody has TS data" is false |

Two observations decided the direction:

1. **None of these has an interactive front end.** All of them take reactant and product 3D
   structures and return a TS; none lets a chemist *draw* one.
2. **The field is questioning its own evaluation.** A 2026 ChemRxiv preprint is titled *"Are we
   measuring the right thing? Evaluation practice for machine-learned transition states and
   reaction barriers"* (doi:10.26434/chemrxiv.15009215). When a field publishes that, its
   evaluation layer is soft.

**Decision:** do not build another predictor. Build the **interaction layer**, where a chemist
draws a TS, and the **evaluation**: scored on unselected current literature against the quantity
chemists care about, which is selectivity.

## 2. Viewers: excellent post-processors, and none of them takes a drawing

| tool | strength | what it cannot do |
|---|---|---|
| **VMD** (Stone et al., 2009) | real-time GPU orbitals from basis coefficients, ≥10 fps | needs a finished QM calculation; no TS construction |
| **ISOLDE** (Croll, *Acta Cryst.* D74, 2018) | interactive tugging of structures in ChimeraX at 30–60 fps | proteins and ground states, not reactions |
| **GaussView** | the incumbent for IRC, normal modes and surfaces | blocking batch `cubegen`; bonds drawn by distance cutoff |
| **IQmol, Avogadro** | sketch a molecule, minimise it in a group meeting | ground states only; Avogadro shows one optimisation frame at a time |

All of them treat a bond as present or absent, by distance or by integer order. A forming bond
at 2.2 Å either pops into existence or never appears. **lobile treats the bond order as a float
throughout**, from the drawing through the force field and restraints to the display, where
partial bonds are dotted. That is the data-model change that makes "draw a TS" possible.

## 3. Fast methods: can they hold a DFT saddle at all?

The original pitch flagged the key risk: universal ML potentials are trained near equilibrium
and may be unreliable at saddle points. We measured it instead of assuming it.

**Protocol.** Start Sella (a saddle optimiser) at the exact DFT TS. Count a method as "keeping"
the saddle if it ends with one imaginary frequency and every forming and breaking bond within
0.20 Å. The test set is 28 TSs: the Boger tetrazine cascade at M06-2X, plus two Diels–Alders.

| method | kept the DFT saddle | one imaginary mode | median time |
|---|---|---|---|
| **GFN1-xTB** | **17/28** | 24/28 | 61 s |
| ANI-2x | 13/28 | 20/28 | 61 s |
| AIMNet2 | 12/28 | 24/28 | 65 s |
| MACE-OFF23-M | 10/28 | 18/28 | 1304 s |
| GFN2-xTB (the usual default) | 9/28 | 14/28 | 57 s |
| GFN-FF | 0/28 | 7/28 | 48 s |

**What this showed:**

- Even the best fast method loses about 40% of DFT saddles. GFN2, which most people reach for,
  loses two thirds.
- GFN1 is clearly better at holding saddles, so **lobile uses GFN1 for structures**. That choice
  was made here, early, on data.
- A saddle search from a *perturbed* DFT TS (0.05–0.2 Å of noise) loses half of the saddles GFN1
  can hold. The basin of attraction is narrower than any drawing can hit, so **chasing the saddle
  directly is the wrong target for a drawing tool.**

That last point led to the core design: **do not chase the saddle; build a restrained minimum
shaped by the drawn half bonds.**

## 4. Partial-bond and reactive force fields: the closest prior art

These are the methods that, like lobile, try to describe a TS without full quantum chemistry. We
installed and ran each of them.

| method | idea | what happened on our data |
|---|---|---|
| **ReaxFF**, 5 stock parameter sets (LAMMPS) | bond orders computed from distance, reactive by construction | **Fails on a Diels–Alder.** 0–2 imaginary modes, bonds off by 0.6–8 Å. Unusable for organic TSs without reparameterisation. |
| **EVB** (empirical valence bond, MMFF diabats) | mix reactant and product force fields with a coupling term | Lands near a symmetric Diels–Alder, but **needs a coupling fitted per reaction** and misses asynchronicity: Cp + acrolein comes out symmetric (2.27/2.27 Å vs DFT 2.36/2.10). |
| **SEAM** (seam of crossing of two force fields) | TS at the minimum-energy crossing point | Fast (0.1–0.5 s), but needs a per-reaction offset fit and is symmetric. **Can type only 47 of 87 TSs**: MMFF needs integer valences, so radicals, Li/Na/K salts and borohydrides are out. Core RMSD 0.32 Å on the ones it can do. |
| **Q2MM / TSFF** (MacroModel MM3*) | TS force fields fitted per reaction class | **Integration failure.** Hours of atom-type merging and hand-splicing of `.fld` files; the shipped Rh TSFF still dies with a Fortran conversion error. |

**The common limitation:** every one of these needs parameters for each reaction, or cannot
represent the reagents found in real total syntheses, or both. None takes a drawing.

## 5. Where lobile sits

| capability | ML TS predictors | viewers | reactive FFs | **lobile** |
|---|---|---|---|---|
| input is a 2D drawing with partial bonds | no (needs reactant + product 3D) | no | no | **yes** |
| works without fitting per reaction | yes | n/a | no | **yes** (one global half-bond table) |
| handles radicals, Li/Na/K, boron | varies | n/a | no (SEAM 47/87) | **yes** (all 87 references run) |
| interactive, seconds | no | post-processing only | yes | **yes** |
| validated on unselected current literature vs experiment | no | n/a | no | **yes** (12/12 at r2SCAN-3c, p = 0.0002) |

**The gap, in one line:** nobody lets a chemist draw a transition state and get a DFT-grade
structure and a selectivity call in seconds. lobile does. We measured that it works, and the
alternatives above show why it did not already exist.

## 6. What we deliberately did not do

- **Train a new ML predictor.** The space is crowded (section 1), and our results show that a
  physics-based restrained minimum is already DFT-ready. A predictor can plug in behind the same
  editor later and be scored on the same benchmark.
- **Solve conformer search.** CREST and similar tools exist. Our question is the ladder of theory:
  given the conformer, how cheap can the TS structure be? We measured the conformer gap honestly
  (`benchmarks/ts20/RESULTS.md`, "Search or method?") instead of folding it into the headline.
- **Test UMA / OMol25.** The weights are gated, and there was no access during the event.
