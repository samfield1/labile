# Gap evidence for the presentation

Every evaluation of prior art and every failure along the way goes here, because together they
establish the gap lobile fills. Append as things happen; date each entry; give the method/level
and where the raw result lives. Failures count as much as successes.

## The claim these support

Getting a usable TS geometry quickly is still hard. Off-the-shelf fast methods don't hold
saddles reliably, the partial-bond force fields need per-reaction fitting and still miss
asynchronicity, and the slow part for a chemist is preparation (drawing, charge, partial bonds),
not the quantum chemistry.

## Prior-art evaluations

### 2026-12-12 — fast ground-state methods asked to hold DFT TSs
Protocol: Sella (Cartesian, FD Hessian) started AT the DFT TS; kept = 1 imaginary and forming/
breaking pairs within 0.20 Å. 28 TSs (26 Boger IEDDA cascade, M06-2X/SMD; 2 Diels–Alder,
B3LYP-D3BJ/def2-SVP gas). Full table: `benchmarks/methods/RESULTS.md`.

| Method | Kept | 1 imaginary | Median time |
|---|---|---|---|
| GFN1-xTB | 17/28 | 24/28 | ~61 s |
| ANI-2x | 13/28 | 20/28 | ~61 s |
| AIMNet2 | 12/28 | 24/28 | ~65 s |
| MACE-OFF23-M | 10/28 | 18/28 | 1304 s |
| GFN2-xTB | 9/28 | 14/28 | ~57 s |
| GFN-FF | 0/28 | 7/28 | ~48 s |

Takeaway: even the best fast method loses ~40% of DFT saddles; GFN2 (the usual default) loses
two thirds. GFN1 + ANI-2x together keep 23/28. Led to GFN1 becoming lobile's default.

### 2026-12-12 — partial-bond / reactive force fields on Diels–Alder
Same protocol; DFT refs butadiene+ethylene (2.273/2.270 Å, sync) and Cp+acrolein endo
(2.36/2.095 Å, async). Raw: `benchmarks/methods/results/results_da_ff.jsonl`.

| Method | Butadiene+ethylene | Cp+acrolein | Time |
|---|---|---|---|
| ReaxFF, 5 stock sets (cho, lg, budzien, rdx, mattsson) | fails: 0–2 imaginaries, bonds off 0.6–8 Å | fails | 1–4 s |
| EVB (MMFF94 diabats, H12 + offset fit on butadiene) | 1i, 2.263/2.263 | 1i, 2.27/2.265 — symmetric, misses async | 0.3 s fit + 0.3 s |
| SEAM (offset 0) | 2.111/2.111 | 2.115/2.113 | 0.1–0.3 s |
| SEAM (offset fit on butadiene) | 2.272/2.272 | 2.28/2.275 — symmetric | 6.8 s fit + 0.5 s |
| Q2MM/TSFF (MM3*) | pending | pending | — |

Takeaway: ReaxFF without reparameterisation is unusable for organic TSs. EVB/SEAM are instant and
land near the saddle, but need a per-reaction fit and can't reproduce substituent-driven
asynchronicity. Useful as a seed, not an answer.

**UNVERIFIED (2026-12-12 night):** the control fails. lobile's `sella_ts` from the DFT TS + 0.05 Å
noise keeps 8 of the 17 saddles that the raw-Sella benchmark held, so these rows understate what
a correct refinement would reach. Hypothesis to test first: lobile reuses one tblite calculator
(SCF restarted from the previous wavefunction) and lands on a different electronic state for
the zwitterionic Boger TSs; the DA TSs agree in both harnesses.

<!-- prepbench:auto:start -->
### 2026-12-12 — automatic drawing → TS benchmark (auto-generated)
From a drawing (fresh 3D embedding, forming/breaking bonds at 0.5), how often does each lobile route reach the DFT saddle at GFN1-xTB? Full table: `benchmarks/methods/PREP_RESULTS.md`.

| route | hits / all | hits where GFN1 holds the saddle | crashed | median s |
|---|---|---|---|---|
| DFT TS + 0.1 Å noise | 4/28 | 4/17 | 0 | 56 |
| DFT TS + 0.2 Å noise | 5/28 | 4/17 | 0 | 66 |
| DFT TS + 0.3 Å noise | 4/28 | 4/17 | 0 | 74 |
| drawing → Sella | 2/28 | 2/17 | 0 | 75 |
| drawing (right face) → Sella | 2/28 | 2/17 | 0 | 60 |
| drawing → Quick clean → Sella | 3/28 | 3/17 | 0 | 60 |
| drawing (right face) → Quick clean → Sella | 3/28 | 3/17 | 0 | 57 |
| drawing → guided TS (lobile button) | 8/28 | 6/17 | 0 | 256 |
| drawing (right face) → guided TS | 8/28 | 6/17 | 0 | 256 |
| drawing → auto TS (scan + Sella) | 5/28 | 5/17 | 0 | 94 |
| drawing (right face) → auto TS | 4/28 | 4/17 | 0 | 74 |
| perturb0.05_- | 8/28 | 8/17 | 0 | 48 |

Failures where GFN1 itself holds the saddle (153; these are preparation failures, the gap a TS force field would target):

- TS-S2 [DFT TS + 0.1 Å noise]: lost saddle
- TS-S3 [DFT TS + 0.1 Å noise]: lost saddle
- TS-S6 [DFT TS + 0.1 Å noise]: lost saddle
- TS-S7 [DFT TS + 0.1 Å noise]: lost saddle
- TS-S9 [DFT TS + 0.1 Å noise]: lost saddle
- TS10 [DFT TS + 0.1 Å noise]: lost saddle
- TS13 [DFT TS + 0.1 Å noise]: other saddle (Δpair 0.29, core 0.10)
- TS14 [DFT TS + 0.1 Å noise]: lost saddle
- TS4 [DFT TS + 0.1 Å noise]: other saddle (Δpair 0.29, core 0.11)
- TS5 [DFT TS + 0.1 Å noise]: lost saddle
- TS6 [DFT TS + 0.1 Å noise]: lost saddle
- TS7 [DFT TS + 0.1 Å noise]: lost saddle
- TS8 [DFT TS + 0.1 Å noise]: lost saddle
- DA-butadiene-ethylene [DFT TS + 0.2 Å noise]: lost saddle
- DA-cp-acrolein-endo [DFT TS + 0.2 Å noise]: lost saddle
- TS-S2 [DFT TS + 0.2 Å noise]: lost saddle
- TS-S3 [DFT TS + 0.2 Å noise]: lost saddle
- TS-S6 [DFT TS + 0.2 Å noise]: lost saddle
- TS10 [DFT TS + 0.2 Å noise]: lost saddle
- TS13 [DFT TS + 0.2 Å noise]: other saddle (Δpair 0.29, core 0.12)
- TS14 [DFT TS + 0.2 Å noise]: lost saddle
- TS4 [DFT TS + 0.2 Å noise]: other saddle (Δpair 0.31, core 0.88)
- TS5 [DFT TS + 0.2 Å noise]: lost saddle
- TS6 [DFT TS + 0.2 Å noise]: lost saddle
- TS7 [DFT TS + 0.2 Å noise]: lost saddle
- TS9 [DFT TS + 0.2 Å noise]: lost saddle
- DA-butadiene-ethylene [DFT TS + 0.3 Å noise]: lost saddle
- TS-S2 [DFT TS + 0.3 Å noise]: other saddle (Δpair 3.75, core 1.52)
- TS-S3 [DFT TS + 0.3 Å noise]: lost saddle
- TS-S6 [DFT TS + 0.3 Å noise]: lost saddle
- TS-S9 [DFT TS + 0.3 Å noise]: other saddle (Δpair 0.66, core 0.48)
- TS10 [DFT TS + 0.3 Å noise]: lost saddle
- TS13 [DFT TS + 0.3 Å noise]: other saddle (Δpair 0.31, core 0.31)
- TS14 [DFT TS + 0.3 Å noise]: lost saddle
- TS16 [DFT TS + 0.3 Å noise]: lost saddle
- TS4 [DFT TS + 0.3 Å noise]: lost saddle
- TS5 [DFT TS + 0.3 Å noise]: lost saddle
- TS6 [DFT TS + 0.3 Å noise]: lost saddle
- TS7 [DFT TS + 0.3 Å noise]: lost saddle
- DA-butadiene-ethylene [drawing → Sella]: lost saddle
- DA-cp-acrolein-endo [drawing → Sella]: lost saddle
- TS-S3 [drawing → Sella]: other saddle (Δpair 0.18, core 0.85)
- TS-S6 [drawing → Sella]: lost saddle
- TS-S7 [drawing → Sella]: lost saddle
- TS-S9 [drawing → Sella]: other saddle (Δpair 0.94, core 0.58)
- TS10 [drawing → Sella]: other saddle (Δpair 0.96, core 0.67)
- TS13 [drawing → Sella]: other saddle (Δpair 0.26, core 0.10)
- TS14 [drawing → Sella]: lost saddle
- TS4 [drawing → Sella]: other saddle (Δpair 0.21, core 0.07)
- TS5 [drawing → Sella]: other saddle (Δpair 0.25, core 0.25)
- TS6 [drawing → Sella]: lost saddle
- TS7 [drawing → Sella]: other saddle (Δpair 0.24, core 0.22)
- TS8 [drawing → Sella]: lost saddle
- TS9 [drawing → Sella]: lost saddle
- DA-butadiene-ethylene [drawing (right face) → Sella]: lost saddle
- DA-cp-acrolein-endo [drawing (right face) → Sella]: lost saddle
- TS-S3 [drawing (right face) → Sella]: other saddle (Δpair 0.24, core 0.10)
- TS-S6 [drawing (right face) → Sella]: other saddle (Δpair 0.24, core 0.09)
- TS-S7 [drawing (right face) → Sella]: other saddle (Δpair 3.24, core 1.26)
- TS-S9 [drawing (right face) → Sella]: lost saddle
- … 93 more in PREP_RESULTS.md
<!-- prepbench:auto:end -->

## Failures and friction along the way (each is evidence of the gap)

- **Q2MM / MacroModel 2025 integration** (2026-12-12): needed a merged atom.typ (stock + Q2MM);
  Q2MM `.fld` files are substructures that must be spliced into mm3.fld by hand; only
  substructures whose names contain "OPT" are used; the shipped Rh TSFF still fails with a
  Fortran conversion error. Hours of setup before a single TSFF energy.
- **ReaxFF via LAMMPS** (2026-12-12): cluster module missing libraries; needed pip lammps + mpich;
  "Atom-IDs must be mapped" until `atom_modify map array`; the lg set needs `lgvdw yes`. Then
  every stock set fails the DA TS anyway.
- **SEAM offset fit** (2026-12-12): Nelder–Mead stuck at the initial guess; a grid scan was
  needed. Fitting is per reaction.
- **Beckmann (Stoltz hunterine oxime) gas-phase DFT TS** (2026-12-12): B3LYP-D3BJ/def2-SVP OptTS
  from a concerted guess converged (1 imaginary, −585 cm⁻¹) to a C5 shift in a fully separated
  ion pair (N–O 3.01, S–Cl 2.63 Å, Cl⁻ gone), not the concerted step. Gas-phase DFT silently
  changes the mechanism for ionic TSs; solvent (CPCM CH2Cl2) rerun parked.
- **GFN2-xTB as default** (2026-12-12): lost 19/28 saddles; GFN1 held more.
- **Orbital basis mismatch** (2026-12-12): GFN1 orbitals were being drawn on the GFN2 basis
  (lobile bug, fixed in b6c111b). IPEA1-xTB's basis isn't exported by xtb, so its orbitals can't
  be drawn at all.
- **lobile's own TS embedder crashed on a drawn Diels–Alder** (2026-12-12, found by the
  automatic benchmark's first smoke run): a 1.5 bond off a ring (the diene's central bond in the
  TS) became an RDKit aromatic bond, which RDKit refuses outside rings, so every drawing → TS
  route died before any chemistry. Fixed (Kekulé pattern off-ring). Shows why the benchmark has
  to run automatically: by-hand testing never drew that bond as 1.5.
- **lobile's embedder ignored every partial bond between separate molecules** (2026-12-12,
  benchmark smoke run 2): RDKit embeds disconnected fragments one at a time by default, which
  throws away inter-fragment distance bounds, i.e. the forming bonds of any bimolecular TS. Drawn
  Diels–Alder pairs came back 3–6 Å apart. Fixing that exposed a third failure: RDKit's van der
  Waals lower bounds between the fragments contradict a 2.2 Å partial bond ("bad bounds"), so
  those bounds are now relaxed until triangle smoothing succeeds. All 28 references now embed in
  under 0.5 s (first conformer 0.16–0.8 Å core RMSD from DFT; best of 12, 0.10–0.36 Å).
- **Basin of attraction is small**: Sella at GFN1 from the DFT TS plus 0.2 Å RMS Cartesian noise
  lost both Diels–Alder saddles (0 imaginaries); 0.05 and 0.1 Å recover both. Sella's catchment is
  roughly 0.1–0.2 Å RMS per coordinate, tighter than what a drawing gives, which is the case for
  better preparation.
- **Tooling for TS trajectories**: Avogadro shows one ORCA optimisation frame at a time with no
  energy plot (GaussView-style trajectory view is missing in the free tools); lobile's path panel
  was re-enabled to cover it.
- **UMA** untested: gated weights, no access during the event.
- **Process failure**: hours spent benchmarking ground-state methods when the target was the
  partial-bond force fields. Worth one line in the talk: even the evaluation is easy to misaim
  without a tool that frames the TS question.
