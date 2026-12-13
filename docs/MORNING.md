# Morning, 2026-12-13

Full write-up is in `benchmarks/ts20/RESULTS.md`, with draft figures in `figures/ts20_*.png`. The
night's timeline is in `docs/NIGHT-LOG.md`. Everything is on branch `overnight-viewer`.

## Headline (87 published DFT TSs; 12 competing pairs from 9 total syntheses; GFN1/GFN2-xTB, gas phase)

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
   - **The bottleneck is conformer choice, and it is not clear that xTB is the one at fault.**
     - After CREST, GFN2 puts 41 of 75 "wrong" conformers *below* the authors'.
     - AIMNet2 (ωB97M-D3-trained ML) agrees with GFN2 case by case (26 vs 27 of 51).
     - Put the authors' conformer into the pool and let xTB pick the lowest: selectivity drops
       10/12 → 6/12.
     - Two readings remain: xTB and AIMNet2 share a bias, or the published TS conformers are often
       not the lowest, which would make the reference ΔΔG‡ conformer-dependent.
     - Deciding between them needs DFT single points on about 60 structures (CREST conformers of
       the 12 pairs). That is worth asking for as the first job today. See "Search or method?" in
       RESULTS.md.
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
`tsff.ts_minimize`, with 30 FF conformers, a face filter, GFN1 ranking and polish of the best 3.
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
3. **Evidence.** 87 TSs from 2025–26 total syntheses. With the right conformer the instant energy
   calls the diastereoselectivity 10/12, beating GFN2 at the DFT geometries.
4. **Honest gap.** From the drawing alone, conformer choice in big flexible systems costs you
   (9/12, noisy). The gap is conformer choice. Two independent cheap methods (GFN2 and AIMNet2)
   both say many published TS conformers are not the lowest. That is either a shared bias or a
   finding about the references; a few DFT single points decide which. The prior art (SEAM, EVB, ReaxFF, Q2MM) either
   needs per-reaction parameters or cannot type half the molecules (`docs/GAP-EVIDENCE.md`).
5. **Demo.** Draw Diels–Alder endo and exo, press M, compare energies.

## Housekeeping

- **EC2.** Two m8azn boxes were used: i-0df224efbdcbaf3b9 and i-030632de0ef2a0e7c. Both were set
  to self-terminate at 16:50 UTC; see NIGHT-LOG for when they were actually terminated.
- **EC2 vs garibaldi.** EC2 was 4.3× faster per core than garibaldi on the same job, with no
  queue.
- **Garibaldi.** No jobs of mine are left.
