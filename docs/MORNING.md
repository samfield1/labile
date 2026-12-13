# Morning, 2026-12-13

Full write-up is in `benchmarks/ts20/RESULTS.md`, with draft figures in `figures/ts20_*.png`. The
night's timeline is in `docs/NIGHT-LOG.md`. Everything is on branch `overnight-viewer`.

## Headline (87 published DFT TSs; 12 competing pairs from 8 total syntheses; xTB + r2SCAN-3c, gas phase)

1. **Partly true: the theory holds once the conformer is right.** A restrained minimum with the
   half bonds held is the DFT TS to within 0.08 Å on the reaction centre (0.13 Å for all heavy
   atoms) when it starts in the authors' conformer. Its instant energy (a GFN2 single point) gets
   the selectivity sign 10/12 with a 1.3 kcal/mol MAE against DFT ΔΔG‡ (p ≈ 0.02). That beats GFN2
   evaluated on the DFT geometries themselves (8/12, 2.0 kcal/mol). This is the holy-grail number,
   but it comes from a start lobile is not given.
2. **From the drawing alone, the conformer is the gap.**
   - On the 28 older, smaller TSs the button is at the ceiling: core 0.09 Å.
   - On the 59 total-synthesis TSs (35–85 atoms) every engine lands in another conformer: core
     about 0.5 Å, heavy-atom RMSD about 2 Å.
   - Selectivity from the drawing: 9/12 sign, 5.3 kcal/mol MAE (M4, GFN2 SP). That is a real but
     noisy signal.
   - Constrained CREST improves the structure (core 0.46 → 0.37 Å) but not the selectivity (6/12).
   - **Settled by DFT (r2SCAN-3c single points, 140 structures, ORCA on garibaldi):**
     - A GFN1 restrained minimum in the authors' conformer scored at r2SCAN-3c gives **12/12
       (p = 0.0002), MAE 1.5**, matching the published TS itself (10/12, 1.5). The restrained
       structure is DFT-grade. (Afternoon update; the GFN2-structure run gave 10/12, 1.6.)
     - GFN2 is biased toward CREST conformers (23 vs 9 against r2SCAN-3c's 16 vs 19). That is why
       an xTB pick from a pool loses selectivity (6/12), while an r2SCAN-3c pick loses one pair
       (9/12).
     - Most of the big "button is lower" cases are **not conformers**. Either the counter-ion moved
       (K, Li, Na; the drawing has no metal contacts) or spectator bonds changed (palhinine new
       C–O, pseudolaric silyl swap).
     - New: the spectator-topology guard in `ts_minimize` (engine M4g in the benchmark).
       - It changes 2/87 structures.
       - Palhinine selectivity goes from 2.7 to 13.3 kcal/mol, against DFT 13.2.
       - MAE drops 6.1 → 5.1 on a matched rerun, and the sign count stays 9/12.
     - pgd2 and the cyclolignan tBu TSs may have published conformers 1–4 kcal/mol above the lowest
       at r2SCAN-3c. Worth a look, not a claim.
3. **Speed.** The partial-bond FF alone gives a TS-shaped structure in 0.35 s, with the same core
   error as the 15 s GFN1 button.
4. **Basin check (Sella at GFN1 from the button's structure).**
   - From the M4 button, 20/85 reach the DFT saddle; from M6, 25/84.
   - On the older set M6 gets 14/28. GFN1 itself holds only 17/28 even when started at the DFT
     TS, so 17 is the ceiling there.
   - 71/85 runs from M4 end on *some* first-order saddle. As with the structures, the gap is the
     conformer.

## What the button should be

The **TS minimize** button is wired: UI button plus key **M**, server op `tsmin`,
`tsff.ts_minimize`, with 30 FF conformers, a face filter, a spectator-topology guard, GFN1
ranking and polish of the best 3.
It takes about 15 s on a 40-atom TS and 0.25 s on the Diels–Alder.

For live dragging, use `polish=0` (FF only, sub-second). The 71 s CREST variant (M6) is not
worth it.

## Needs you

- **Charges.** Most are neutral models as the authors computed them.
  - palhinine is −1. I derived that from its model containing BH(sBu)3⁻ without Li. Please check.
- **daphnepapytone.** The "TS" coordinates already have the hydride on carbon, so there are no
  fidelity pairs; it is used for energy only.
- **pseudolaric.** The backside C···C at 3.0 Å is drawn as 0.5, which is wrong by the convention.
- **Asynchronous Diels–Alders.** The drawing rule (WBO ≥ 0.08) picks up only the short bond. A
  chemist would draw both.
- **acaulone.** I could not map its pair labels to major/minor with certainty.
- **Excluded.** laetevirenol, arnicenone and owerreine: image-only SI or no TS coordinates.

## A story for the talk

1. **Problem.** Getting a TS takes half an hour of preparation for seconds of QM.
2. **Claim.** A textbook drawing with float bonds is enough, because a restrained minimum *is* the
   TS (0.08 Å).
3. **Evidence.** 87 TSs from 2025–26 total syntheses.
   - With the right conformer, the instant energy calls the diastereoselectivity 10/12, beating
     GFN2 at the DFT geometries.
   - At r2SCAN-3c the restrained structure calls all 12 pairs (p = 0.0002), with the same average
     error as the published saddle (1.5 kcal/mol).
4. **Honest gap.** From the drawing alone, conformer choice in big flexible systems costs you
   (9/12, noisy). DFT single points show why: xTB ranks conformers with a bias, and the button
   can move a counter-ion or a silyl group. Both fixes are concrete: metal contacts as drawn
   float bonds, a topology guard (done), and r2SCAN-3c rescoring of the last 3–5 candidates
   (minutes). The prior art (SEAM, EVB, ReaxFF, Q2MM) either
   needs per-reaction parameters or cannot type half the molecules (`docs/GAP-EVIDENCE.md`).
5. **Demo.** Draw Diels–Alder endo and exo, press M, compare energies.

## Housekeeping

- **EC2.** Two m8azn boxes were used: i-0df224efbdcbaf3b9 and i-030632de0ef2a0e7c. Both were
  terminated at about 00:30 once the work finished.
- **EC2 vs garibaldi.** EC2 was 4.3× faster per core than garibaldi on the same job, with no
  queue.
- **Garibaldi.** All of my jobs finished: 8 ORCA jobs, M4g and M4_gar. Job dirs are
  `~/claude-jobs/ts20-r2scan` (ORCA outputs, keep for the SI) and `~/claude-jobs/ts20`.
