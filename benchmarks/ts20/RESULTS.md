# Drawing -> TS minimize -> DFT TS: results (night of 2026-12-12)

All numbers below come from `results/*.jsonl` via `summarize.py`; the tables at the end are generated.
Compute: EC2 m8azn (AMD EPYC 9R05, 5 GHz), one core per TS. All structures are GFN1-xTB unless
labelled; energies are electronic, gas phase.

## The claim tested

A chemist draws a **textbook TS** (graph, forming/breaking bonds as 0.5, delocalised as 1.5,
wedges and face, charge, multiplicity, **no coordinates**). One press of lobile's **TS minimize**
returns a restrained minimum. That minimum should be very close to the authors' **DFT TS**, and its
energy should rank competing diastereomeric TSs.

## Data

- 87 published DFT TSs. 28 are older references (Boger/Houk tetrazine cascade, two Diels–Alders, a
  Beckmann). 59 come from 12 total syntheses of 2025–26 (12 of 20 collected were processed in the time available; JACS, JACS Au, Angew, Org Lett, Chem Sci,
  Science), extracted from SI PDFs and XYZ files by `extract_si.py` + `build_refs.py`.
- 12 competing pairs come from 8 papers, with the published ΔΔG‡ (10 numeric, 2 sign-only) and the
  experimental ratio (`data/ts20/pairs.json`).
- Train/test split by paper, fixed before any engine ran:
  - test = leptosphin, cyclolignans, pseudolaric, spiroaspertrione, acaulone, daphnepapytone;
  - the only fitted quantity is the half-bond length table (`calib.json`), fitted on train.
- The drawing is built from the reference by rule (`textbook.py`):
  - rounded GFN1 Wiberg orders;
  - pairs at 0.5;
  - configuration as RDKit stereo tags and face parities.

  The engines never see the reference coordinates; a test checks rotation invariance.

## Measurement 1: structure fidelity (n = 85 TSs with a drawn half bond)

| engine | reaction-centre RMSD (median) | all heavy atoms | worst half bond error | core <= 0.25 A | pass* | s / TS |
|---|---|---|---|---|---|---|
| **Ceiling**: restrained relax started from the DFT TS | **0.08** | **0.13** | 0.19 | **88%** | 44% | 2.6 |
| M0 button as shipped (Pauling 0.5, one embed) | 0.52 | 1.90 | 0.34 | 27% | 9% | 13 |
| M0c calibrated half-bond lengths | 0.46 | 1.83 | 0.20 | 36% | 20% | 18 |
| M2 partial-bond FF only (no QM) | 0.48 | 1.99 | 0.23 | 25% | 15% | **0.35** |
| M4 FF ensemble (30) + GFN1 polish | 0.46 | 1.84 | 0.19 | 36% | 19% | 15 |
| M6 M4 + constrained CREST + GFN2 ranking | 0.37 | 1.79 | 0.19 | 46% | 21% | 71 |
| SEAM on MMFF diabats (prior art; 47/87 typable) | 0.32 | 1.77 | 0.16 | 40% | 15% | 2.1 |

\*pass = core <= 0.25 A **and** every forming/breaking bond within 0.15 A (stated before the run).

What this says:

1. **The theory holds at the level of the surface.** Started in the right basin, the restrained
   minimum sits 0.08 A from the DFT TS on the reaction centre, and 0.13 A over all heavy atoms. At
   GFN2 the figure is 0.07 A. "A restrained minimum shaped by half bonds" is the DFT TS, to within
   what matters for a picture.
2. **From a drawing, the conformer decides.**
   - On the 28 smaller older TSs, M4 gets core 0.09 A, close to the ceiling (0.07).
   - On the 59 total-synthesis TSs (35–85 atoms, flexible rings, Li/K/B reagents), every engine
     lands in another conformer: heavy-atom RMSD about 2 A, core 0.4–1.2 A.
   - Constrained CREST helps the structure (core 0.46 -> 0.37 A) at 5x the cost.
   - Several of these are not search failures. GFN1 and GFN2 rank a different conformer lower than
     the authors' (pgd2 TS-2: 8 kcal/mol on the restrained GFN1 surface).
3. **Half-bond lengths:** the calibration (one ratio per element pair) halves the bond error
   (0.34 -> 0.20 A).
   - At the ceiling every non-C–C pair is within 0.15 A 89–100% of the time.
   - Forming C–C in the DFT TSs spans 1.97–3.17 A (asynchronous Diels–Alder, SN2, backside
     attack), so a uniform 0.5 caps C–C at 37%. A user can draw the long bond as 0.3, but the
     benchmark rule does not.
4. **Speed:** the FF alone gives a TS-shaped structure in 0.35 s with the same core error as the
   GFN1-based buttons.
5. **Fixes made along the way (all in lobile):**
   - the embedder now closes the forming ring (Diels–Alder core 0.45 -> 0.04 A);
   - open-shell Wiberg orders were garbage;
   - SCF smearing fallback.

## Measurement 2: instant energy vs selectivity (12 pairs; ΔE = E(minor) − E(major), positive = right)

| structure | energy | sign right | MAE vs DFT ΔΔG‡ (10 numeric) |
|---|---|---|---|
| published DFT TS | GFN1 SP | 8/12 | 3.4 |
| published DFT TS | GFN2 SP | 8/12 | 2.0 |
| **ceiling** (GFN1 restrained relax from DFT TS) | **GFN2 SP** | **10/12** | **1.3** |
| ceiling, relaxed at GFN2 instead | GFN2 SP | 8/12 | 1.7 |
| **M4 button from the drawing** | **GFN2 SP** | **9/12** | **5.3** |
| M4 button from the drawing | GFN1 SP | 8/12 | 5.3 |
| M6 (CREST + GFN2) | GFN2 SP | 6/12 | 4.9 |
| M0 as shipped | GFN2 SP | 6/12 | 27.7 |

How to read it:

- 12 pairs is a small sample. The ceiling's 10/12 has p ≈ 0.02 under coin-flipping, and M4's 9/12
  has p ≈ 0.07.
- Most published ΔΔG‡ are 0.6–2.3 kcal/mol, the size of a semiempirical error.
- The ceiling numbers are the **holy-grail evidence**. In the authors' conformer, a 2 s restrained
  GFN1 minimum plus a GFN2 single point gives the right sign 10/12 times with a 1.3 kcal/mol MAE.
  That beats GFN2 evaluated at the DFT geometries themselves.
- The drawing-only numbers say the same thing as measurement 1: the energy is only as good as the
  conformer. Wrong-conformer noise is several kcal/mol and occasionally tens.

## Search or method? (where the conformer gap comes from)

For every TS where the button lands in another conformer (heavy RMSD > 0.5 A), compare its
energy with the restrained minimum started in the authors' conformer. Both are restrained minima
under the same half-bond restraints, relaxed and scored at the same level:

| comparison | n | button lower (xTB prefers it) | within 0.5 kcal/mol | button higher (search missed) |
|---|---|---|---|---|
| M4 vs ceiling, both GFN1 | 81 | 25 | 14 | 42 |
| M6 (CREST) vs GFN2 ceiling, both GFN2 | 75 | **41** | 11 | 23 |

After a real conformer search, xTB puts more than half the "wrong" conformers *below* the
authors'. Either GFN2 disagrees with DFT on conformer order, or the authors did not report their
lowest conformer; only DFT on these structures can decide.

Selectivity when each side takes the lowest-energy structure from a pool (sign right / MAE in
kcal/mol vs DFT ΔΔG‡):

| pool | GFN2 SP | GFN1 SP |
|---|---|---|
| ceiling only (authors' conformer) | **10/12, 1.3** | 7/12, 2.1 |
| M4 | 9/12, 5.3 | 8/12, 5.3 |
| M6 | 6/12, 4.9 | 3/12, 6.9 |
| M4 + M6 | 6/12, 4.9 | 6/12, 6.8 |
| ceiling + M4 + M6 | 6/12, 4.2 | 5/12, 3.8 |

Adding the authors' own conformer to the pool and letting xTB pick drops 10/12 to 6/12. So
instant selectivity is limited by **conformer choice**, not by the TS-shaping step. M4's 9/12
partly reflects a shallower search that stays near the drawn-in conformers.

**Whose conformer ranking is wrong?** As an independent check, AIMNet2 (an ML potential trained on
ωB97M-D3, closed-shell, H/B/C/N/O/F/Si/P/S/Cl/As/Se/Br/I) rescored the same structures as single
points (`results/aimnet2/`):

| M6 (CREST) vs authors' conformer, both GFN2-relaxed | n | CREST conformer lower | within 0.5 | authors' lower |
|---|---|---|---|---|
| AIMNet2 SP | 51 | 26 | 8 | 17 |
| GFN2 SP | 51 | 27 | 8 | 16 |

The two methods agree almost one for one. So "xTB ranks conformers wrongly" is **not** shown. The
equally likely reading is that the published TS is often not the lowest conformer under these
restraints. In that case the DFT ΔΔG‡ we score against depends on the authors' conformer choice,
and a broader search would revise it.

### The DFT tiebreak: r2SCAN-3c single points (ORCA 6.1, garibaldi, `dftsp/`)

The run covered 140 single points: 35 TSs in the 12 pairs, each in 4 geometries (the published DFT
TS, the GFN2 restrained relax of the authors' conformer = oracle2, M6, M4). Median time was 89 s
on 16 cores. Gas phase, electronic energies.

**Is the restrained structure good enough for a DFT energy?** Yes.

| geometry, scored by r2SCAN-3c | sign right | MAE vs published ΔΔG‡ |
|---|---|---|
| published DFT TS | 10/12 | 1.5 |
| **GFN1 restrained minimum, authors' conformer (what the GFN TS button makes)** | **12/12** (p = 0.0002) | **1.5** |
| oracle2: GFN2 restrained minimum, authors' conformer | 10/12 | 1.6 |
| M4 button | 6/12 | 3.6 |
| M6 button (CREST) | 7/12 | 6.9 |
| pool oracle2 + M6, lowest r2SCAN-3c per side | 9/12 | 2.5 |
| pool oracle2 + M6, lowest GFN2 per side (for comparison) | 6/12 | 3.7 |

A restrained minimum that takes seconds to make stands in for the saddle point at DFT quality
when its conformer is right. That is the core claim, now tested at a DFT level.

**Who is right about the conformers?** On the 35 paired TSs where M6 lands in another conformer:
- r2SCAN-3c puts the CREST conformer lower in 16 cases and the authors' lower in 19;
- GFN2 says 23 and 9;
- GFN2 and r2SCAN-3c agree on the sign of the difference in 63% of cases, r = 0.73.

So GFN2 is biased toward the CREST conformers. That is why letting xTB pick from a pool costs
selectivity, while r2SCAN-3c picking from the same pool loses only one pair.

**What the large differences are.** Comparing bonded connectivity between oracle2 and M6 shows
that most of the big "button is lower" cases are not conformers:
- **The counter-ion moved:** K⁺ in glauconic (−15 kcal/mol), Li⁺ in aogacillin TS-II (−19.5),
  Na⁺ in daphnepapytone. The drawing carries no metal contacts, so the button places the cation
  freely.
- **The spectator chemistry changed:** a new C21–O39 bond in palhinine 33a (−11.4), and a silyl
  Si–O swap in pseudolaric under CREST.
- **Pure conformer differences:** pgd2 and the cyclolignan tBu series. Here r2SCAN-3c puts the
  CREST conformer 1–4 kcal/mol below the published one. These are candidate cases where the
  published conformer is not the lowest, and they are worth a re-optimisation before anyone
  claims it.

**Consequences for the button:**
1. The drawing needs **metal coordination as drawn contacts**, which is a float-bond-order
   feature: Li···O at 0.25.
2. A **spectator-topology guard**. Now in `tsff.topology_changed`, used by `ts_minimize`;
   benchmark engine M4g.
   **M4g result.** Measured against M4 rerun in the same environment (garibaldi), the guard
   changes 2/87 structures (TS-S1 and palhinine 33a) and fidelity medians are unchanged. On
   palhinine the GFN2 ΔE goes from 2.7 to 13.3 kcal/mol, against DFT 13.2. Selectivity is 9/12
   either way, and MAE drops from 6.1 to 5.1 kcal/mol.

   **Run-to-run variation.** The same M4 code on EC2 and on garibaldi gives 9/12 both times, but
   MAE 5.3 vs 6.1. The embedder is not bit-reproducible across library builds, so treat MAE
   differences under about 1 kcal/mol as noise.
3. **Rescore the last few candidates at r2SCAN-3c** (about 1.5 min each on 16 cores). It is not
   instant, but it is what makes a pool safe.

AIMNet2 covers only 4 of the 12 pairs (Li, Na, K reagents and radicals fall outside it), so its
pair-level selectivity (4/4 on every pool) is not informative.

## Measurement 3: basin check (Sella from the structure)

- The control is resolved. lobile's `sella_ts` from the exact DFT TS holds 17/28 saddles, the same
  as raw Sella, so the earlier 8/17 was 0.05 A noise leaving the basin, not a bug.
- Sella (GFN1, unrestrained) started from the button's structure. A hit means 1 imaginary mode,
  every half bond within 0.20 A of DFT, and core RMSD <= 0.30 A (`basin.py`,
  `results/basin_*.jsonl`):

  | start | older 28 | 2025-26 set | all | 1 imaginary (any saddle) | median s |
  |---|---|---|---|---|---|
  | control: the exact DFT TS | 17/28 | n.r. | n.r. | n.r. | n.r. |
  | M4 button | 11/28 | 9/57 | 20/85 | 71/85 | 40 |
  | M6 (CREST + GFN2) | 14/28 | 11/56 | 25/84 | 64/84 | 39 |

  On the older set, M6 reaches 14 of the 17 saddles that GFN1 holds at all. Most runs find
  *a* first-order saddle; on the large set it is usually the same reaction in another conformer.

## Not done / caveats

- Reference set issues:
  - daphnepapytone: its "TS" coordinates have the hydride already on carbon, so there are no
    fidelity pairs; it is used for energy only.
  - pseudolaric: the backside C···C at 3.0 A is drawn as 0.5, which is wrong by the drawing
    convention.
  - Charges are mostly "neutral model". Palhinine is −1, derived from the model containing
    BH(sBu)3⁻ without Li.
- EVB was not run as a button. It needs a fitted coupling and offset per reaction, so it is not a
  drawing-to-structure method.
- Q2MM and ReaxFF are covered in `docs/GAP-EVIDENCE.md`.

---

## Generated tables
### Measurement 1: structure fidelity (lobile TS structure vs DFT TS)

Pass = core RMSD <= 0.25 A and every forming/breaking bond within 0.15 A. Medians over TSs with at least one drawn half bond. Time is the button only (embedding + minimize), one core.

| engine | split | n | core RMSD | heavy RMSD | max abs d err | core<=0.25 | bonds<=0.15 | pass | right face | time s |
|---|---|---|---|---|---|---|---|---|---|---|
| CEILING: M0c relax from DFT TS | train | 57/57 | 0.08 | 0.12 | 0.16 | 98% | 49% | 49% | 100% | 1.68 |
| CEILING: M0c relax from DFT TS | test | 28/30 | 0.10 | 0.53 | 0.22 | 68% | 32% | 32% | 100% | 10.41 |
| CEILING: M0c relax from DFT TS | all | 85/87 | 0.08 | 0.13 | 0.19 | 88% | 44% | 44% | 100% | 2.58 |
| CEILING: GFN2 restrained relax from DFT TS | train | 57/57 | 0.07 | 0.12 | 0.15 | 98% | 51% | 51% | 100% | 1.12 |
| CEILING: GFN2 restrained relax from DFT TS | test | 28/30 | 0.08 | 0.11 | 0.21 | 68% | 32% | 32% | 100% | 5.04 |
| CEILING: GFN2 restrained relax from DFT TS | all | 85/87 | 0.07 | 0.12 | 0.19 | 88% | 45% | 45% | 100% | 2.09 |
| M0 quick_clean (as shipped) | train | 57/57 | 0.36 | 1.62 | 0.27 | 37% | 21% | 14% | 93% | 8.31 |
| M0 quick_clean (as shipped) | test | 28/30 | 0.64 | 2.75 | 0.45 | 7% | 4% | 0% | 100% | 27.48 |
| M0 quick_clean (as shipped) | all | 85/87 | 0.52 | 1.90 | 0.34 | 27% | 15% | 9% | 95% | 13.47 |
| M1 guided front half | train | 57/57 | 0.32 | 1.54 | 0.26 | 44% | 21% | 16% | 96% | 18.19 |
| M1 guided front half | test | 28/30 | 0.58 | 2.59 | 0.45 | 14% | 0% | 0% | 100% | 69.59 |
| M1 guided front half | all | 85/87 | 0.48 | 1.90 | 0.38 | 34% | 14% | 11% | 98% | 32.92 |
| M0c calibrated quick_clean | train | 57/57 | 0.29 | 1.59 | 0.17 | 49% | 49% | 26% | 95% | 9.26 |
| M0c calibrated quick_clean | test | 28/30 | 0.68 | 2.64 | 0.22 | 11% | 29% | 7% | 93% | 26.42 |
| M0c calibrated quick_clean | all | 85/87 | 0.46 | 1.83 | 0.20 | 36% | 42% | 20% | 94% | 18.47 |
| M2 partial-bond FF (no QM) | train | 57/57 | 0.38 | 1.74 | 0.20 | 32% | 40% | 19% | 96% | 0.19 |
| M2 partial-bond FF (no QM) | test | 28/30 | 0.64 | 2.64 | 0.27 | 11% | 29% | 7% | 89% | 0.61 |
| M2 partial-bond FF (no QM) | all | 85/87 | 0.48 | 1.99 | 0.23 | 25% | 36% | 15% | 94% | 0.35 |
| M3 FF + GFN1 polish | train | 57/57 | 0.28 | 1.70 | 0.17 | 44% | 47% | 25% | 95% | 2.10 |
| M3 FF + GFN1 polish | test | 28/30 | 0.65 | 2.53 | 0.22 | 14% | 32% | 11% | 86% | 7.53 |
| M3 FF + GFN1 polish | all | 85/87 | 0.46 | 1.93 | 0.19 | 34% | 42% | 20% | 92% | 4.34 |
| M2e FF ensemble, GFN1-ranked | train | 57/57 | 0.40 | 1.61 | 0.20 | 39% | 39% | 21% | 98% | 1.27 |
| M2e FF ensemble, GFN1-ranked | test | 28/30 | 0.59 | 2.57 | 0.28 | 14% | 29% | 4% | 100% | 3.68 |
| M2e FF ensemble, GFN1-ranked | all | 85/87 | 0.46 | 1.95 | 0.24 | 31% | 35% | 15% | 99% | 2.22 |
| M4 FF ensemble + GFN1 polish | train | 57/57 | 0.26 | 1.64 | 0.17 | 47% | 47% | 26% | 98% | 8.14 |
| M4 FF ensemble + GFN1 polish | test | 28/30 | 0.58 | 2.51 | 0.22 | 14% | 32% | 4% | 100% | 24.01 |
| M4 FF ensemble + GFN1 polish | all | 85/87 | 0.46 | 1.84 | 0.19 | 36% | 42% | 19% | 99% | 14.62 |
| M5 M4 + CREST (GFN-FF, constrained) | train | 56/57 | 0.20 | 1.55 | 0.17 | 57% | 46% | 27% | 100% | 49.92 |
| M5 M4 + CREST (GFN-FF, constrained) | test | 28/30 | 0.54 | 2.34 | 0.22 | 14% | 32% | 7% | 100% | 270.70 |
| M5 M4 + CREST (GFN-FF, constrained) | all | 84/87 | 0.38 | 1.87 | 0.19 | 43% | 42% | 20% | 100% | 75.59 |
| M6 M5 ranked + relaxed at GFN2 | train | 56/57 | 0.20 | 1.45 | 0.17 | 59% | 46% | 29% | 100% | 48.98 |
| M6 M5 ranked + relaxed at GFN2 | test | 28/30 | 0.52 | 2.48 | 0.22 | 21% | 32% | 7% | 100% | 321.25 |
| M6 M5 ranked + relaxed at GFN2 | all | 84/87 | 0.37 | 1.79 | 0.19 | 46% | 42% | 21% | 100% | 71.38 |
| SEAM, MMFF diabats (prior art) | train | 38/57 | 0.27 | 1.44 | 0.16 | 47% | 45% | 18% | 95% | 1.88 |
| SEAM, MMFF diabats (prior art) | test | 9/30 | 0.64 | 2.57 | 0.13 | 11% | 56% | 0% | 100% | 4.75 |
| SEAM, MMFF diabats (prior art) | all | 47/87 | 0.32 | 1.77 | 0.16 | 40% | 47% | 15% | 96% | 2.12 |

### Measurement 2: instant energy vs selectivity

dE = E(minor) - E(major), GFN1-xTB electronic energy, gas phase, kcal/mol, lowest structure per side. Positive = major favoured (right sign). ddG is the paper's DFT Gibbs difference in its solvent model: not the same quantity.

| paper | step | split | DFT ddG | expt | dft | oracle | oracle2 | M0 | M1 | M0c | M2 | M3 | M2e | M4 | M5 | M6 | SEAM |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 01-glauconic | 9-ring enolate C-alkylation | train | 2.3 | epimer not observed | +7.6 | +0.9 | +0.0 | +20.4 | -1.7 | +1.7 | -4.9 | +1.6 | -2.8 | +6.5 | +1.8 | -6.3 |  |
| 02-daphnepapytone | NaBH4 axial vs equatorial | test | 1.55 | epimer not observed | -0.8 | -1.4 | +4.6 | -38.9 | -1.0 | -38.9 | +31.9 | -50.8 | +0.5 | -5.3 | -15.2 | -11.6 |  |
| 03-palhinine | L-Selectride reduction | train | 13.2 | major only | +17.3 | +16.0 | +16.5 | +2.1 | -11.2 | +2.6 | +19.1 | +22.3 | +14.8 | +2.3 | -11.4 | -11.0 |  |
| 04-leptosphin | HPESW aldol | test | 6.36 | 19:1 | +2.4 | +4.1 | +3.9 | -0.2 | +1.0 | -37.5 | -165.7 | +56.7 | +2132.6 | +0.7 | -5.1 | +2.7 |  |
| 05-aogacillin | dioxolanone aldol (19a) | train | None | 19a favoured | +6.2 | +13.6 | +15.6 | +1.5 | +4.8 | -3.0 | +4.8 | +2.8 | -9.2 | -5.9 | -5.9 | -5.9 |  |
| 05-aogacillin | dioxolanone aldol (19b) | train | None | 19b favoured | -2.8 | -1.9 | -1.1 | +2.5 | +0.5 | +1.5 | +4.2 | +8.9 | -7.2 | -4.8 | -4.8 | -4.8 |  |
| 06-cyclolignans | radical cyclization 7a | test | 0.6 | 2.6:1 | +0.5 | +0.1 | -1.3 | -119.6 | +0.9 | +7.3 | -3.2 | -3.6 | +0.2 | +1.7 | -0.1 | -0.3 |  |
| 06-cyclolignans | radical cyclization 7q (tBu) | test | 1.4 | >20:1 | +0.5 | +0.0 | +0.2 | +2.9 | +3.0 | +2.7 | +0.9 | +0.8 | +0.1 | +0.1 | -0.2 | -0.3 |  |
| 07-pgd2 | 5-exo radical cyclization (5a) | train | 1.5 | >=20:1 | +3.0 | +2.9 | +2.8 | +4.2 | -1.1 | -3.8 | +5.7 | +6.0 | +2.5 | +3.4 | -1.3 | -2.3 |  |
| 07-pgd2 | 5-exo radical cyclization (5l, reversed) | train | 1.5 | reversed selectivity | -2.3 | -3.2 | -2.1 | +5.3 | +5.1 | +8.9 | +8.0 | +9.7 | +5.5 | +4.7 | +2.6 | +2.9 |  |
| 08-pseudolaric | (4+3) exo vs endo (11') | test | 1.9 | >100:1 (matches dr) | +9.9 | -0.1 | -0.9 | -10.7 | +12.7 | +0.0 | +0.0 | +0.0 | +11.6 | +18.2 | +12.3 | +8.8 |  |
| 08-pseudolaric | (4+3) exo vs endo (21') | test | 1.1 | n/a | -3.3 | -0.1 | -0.9 | -41.5 | -2.4 | +56.5 | -303.6 | -12.7 | +6.8 | -0.2 | +1.5 | -3.6 |  |

| engine | split | pairs | sign right | MAE vs DFT ddG | Spearman |
|---|---|---|---|---|---|
| dft | train | 6 | 4/6 | 3.7 | 1.00 |
| dft | test | 6 | 4/6 | 3.3 | 0.66 |
| dft | all | 12 | 8/12 | 3.4 | 0.73 |
| oracle | train | 6 | 4/6 | 2.6 | 0.80 |
| oracle | test | 6 | 3/6 | 1.7 | -0.03 |
| oracle | all | 12 | 7/12 | 2.1 | 0.55 |
| oracle2 | train | 6 | 4/6 | 2.6 | 0.80 |
| oracle2 | test | 6 | 3/6 | 2.2 | 0.71 |
| oracle2 | all | 12 | 7/12 | 2.4 | 0.68 |
| M0 | train | 6 | 6/6 | 8.9 | -0.40 |
| M0 | test | 6 | 1/6 | 37.3 | 0.66 |
| M0 | all | 12 | 7/12 | 26.0 | 0.37 |
| M1 | train | 6 | 3/6 | 8.6 | -1.00 |
| M1 | test | 6 | 4/6 | 4.0 | 0.49 |
| M1 | all | 12 | 7/12 | 5.9 | -0.19 |
| M0c | train | 6 | 4/6 | 6.0 | -0.20 |
| M0c | test | 6 | 3/6 | 24.9 | -0.77 |
| M0c | all | 12 | 7/12 | 17.3 | -0.61 |
| M2 | train | 6 | 5/6 | 5.9 | 0.20 |
| M2 | test | 6 | 2/6 | 85.5 | 0.14 |
| M2 | all | 12 | 7/12 | 53.7 | 0.19 |
| M3 | train | 6 | 6/6 | 5.6 | 0.20 |
| M3 | test | 6 | 2/6 | 20.5 | 0.49 |
| M3 | all | 12 | 8/12 | 14.6 | 0.59 |
| M2e | train | 6 | 3/6 | 2.9 | 0.20 |
| M2e | test | 6 | 6/6 | 357.4 | 0.71 |
| M2e | all | 12 | 9/12 | 215.6 | 0.45 |
| M4 | train | 6 | 4/6 | 5.0 | -0.40 |
| M4 | test | 6 | 4/6 | 5.4 | 0.14 |
| M4 | all | 12 | 8/12 | 5.3 | 0.32 |
| M5 | train | 6 | 2/6 | 7.3 | -0.80 |
| M5 | test | 6 | 2/6 | 6.9 | -0.26 |
| M5 | all | 12 | 4/12 | 7.0 | -0.30 |
| M6 | train | 6 | 1/6 | 9.5 | -1.00 |
| M6 | test | 6 | 2/6 | 5.2 | 0.43 |
| M6 | all | 12 | 3/12 | 6.9 | -0.20 |
| dft/GFN2 | train | 6 | 4/6 | 1.6 | 1.00 |
| dft/GFN2 | test | 6 | 4/6 | 2.2 | 0.66 |
| dft/GFN2 | all | 12 | 8/12 | 2.0 | 0.73 |
| oracle/GFN2 | train | 6 | 4/6 | 2.0 | 0.80 |
| oracle/GFN2 | test | 6 | 6/6 | 0.9 | 0.43 |
| oracle/GFN2 | all | 12 | 10/12 | 1.3 | 0.39 |
| oracle2/GFN2 | train | 6 | 4/6 | 2.1 | 1.00 |
| oracle2/GFN2 | test | 6 | 4/6 | 1.4 | 0.43 |
| oracle2/GFN2 | all | 12 | 8/12 | 1.7 | 0.66 |
| M0/GFN2 | train | 6 | 5/6 | 12.9 | -0.40 |
| M0/GFN2 | test | 6 | 1/6 | 37.5 | 0.66 |
| M0/GFN2 | all | 12 | 6/12 | 27.7 | 0.37 |
| M1/GFN2 | train | 6 | 3/6 | 14.0 | -0.40 |
| M1/GFN2 | test | 6 | 5/6 | 6.1 | 0.09 |
| M1/GFN2 | all | 12 | 8/12 | 9.2 | -0.01 |
| M0c/GFN2 | train | 6 | 3/6 | 6.9 | -0.20 |
| M0c/GFN2 | test | 6 | 3/6 | 24.0 | -0.89 |
| M0c/GFN2 | all | 12 | 6/12 | 17.2 | -0.58 |
| M2/GFN2 | train | 5 | 4/5 | 5.6 | nan |
| M2/GFN2 | test | 6 | 1/6 | 83.0 | 0.26 |
| M2/GFN2 | all | 11 | 5/11 | 57.2 | 0.03 |
| M3/GFN2 | train | 6 | 5/6 | 6.1 | 0.20 |
| M3/GFN2 | test | 6 | 1/6 | 22.9 | 0.60 |
| M3/GFN2 | all | 12 | 6/12 | 16.2 | 0.64 |
| M2e/GFN2 | train | 5 | 3/5 | 1.5 | nan |
| M2e/GFN2 | test | 6 | 3/6 | 344.7 | 0.49 |
| M2e/GFN2 | all | 11 | 6/11 | 230.3 | 0.45 |
| M4/GFN2 | train | 6 | 5/6 | 3.9 | -0.20 |
| M4/GFN2 | test | 6 | 4/6 | 6.3 | 0.09 |
| M4/GFN2 | all | 12 | 9/12 | 5.3 | 0.35 |
| M5/GFN2 | train | 6 | 3/6 | 7.2 | -0.80 |
| M5/GFN2 | test | 6 | 3/6 | 6.3 | -0.43 |
| M5/GFN2 | all | 12 | 6/12 | 6.6 | -0.45 |
| M6/GFN2 | train | 6 | 3/6 | 6.6 | -0.80 |
| M6/GFN2 | test | 6 | 3/6 | 3.8 | 0.43 |
| M6/GFN2 | all | 12 | 6/12 | 4.9 | -0.04 |

## Figure: `figures/ts20_pairs.png` (talk figure, sign only)

**(a)** Scoreboard for the 12 competing pairs, one row each, sorted by published ΔΔG‡ (the two
sign-only aogacillin pairs last). A filled mark means ΔE = E(minor) − E(major) > 0, i.e. the
energy picks the product experiment says wins; an empty mark means it picks the other one. The
lowest TS is taken on each side. Columns:
- left pair (control): GFN2-xTB and r2SCAN-3c single points on the authors' published DFT TS;
- shaded pair: the same two single points on lobile's GFN1 restrained minimum, started in the
  authors' conformer.

Footer: pairs right out of 12, and the one-sided sign test against coin flipping (8/12 p = 0.19;
10/12 p = 0.02; 10/12 p = 0.02; 12/12 p = 0.0002).

**(b)** Two pairs drawn from lobile's structures (leptosphin aldol; pgd2 5l, the reversed case that
GFN2 misses and r2SCAN-3c recovers). Dashed bonds are forming or breaking; RMSD is reaction-centre
RMSD to the published TS. All energies are electronic, gas phase.

`figures/ts20_pairs_parity.png` is the earlier magnitude view (ΔE vs published ΔΔG‡, four pairs
drawn); `figures/ts20_pairs_all.png` draws all 12 pairs.

## Update 2026-12-13 afternoon: r2SCAN-3c on the GFN1 structures

The first r2SCAN-3c run used the GFN2 restrained structures (oracle2). The protocol, and the GFN TS
button, use GFN1. Rerunning r2SCAN-3c on the same 35 GFN1 restrained structures (`dftsp/`, suffix
`__oracle`):

| energy on the GFN1 restrained minimum | sign right | one-sided sign test | MAE vs published ΔΔG‡ |
|---|---|---|---|
| GFN2 single point | 10/12 | p = 0.019 | 1.3 |
| **r2SCAN-3c single point** | **12/12** | **p = 0.00024** | **1.5** |
| r2SCAN-3c on the published DFT TS (for comparison) | 10/12 | p = 0.019 | 1.5 |

- r2SCAN-3c fixes both GFN2 misses: aogacillin 19b (−2.8 → +1.7) and pgd2 5l (−0.4 → +0.9).
- It overshoots the two alkali-metal pairs, glauconic (+6.8 vs 2.3) and daphnepapytone (+6.1 vs
  1.55), but both keep the right sign.
- All 12 pairs, no exclusions, from unselected 2025–26 total syntheses.
- **Wording:** the restrained structure *matches* the published TS at r2SCAN-3c (same MAE, 1.5).
  The 12/12 vs 10/12 difference rests on ΔE values near 1 kcal/mol, so it is not evidence that the
  structure is better than the saddle.
