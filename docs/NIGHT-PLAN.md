# Overnight plan, 2026-12-12 → 13 (Samuel back ~09:00), revision 2

## The claim under test (Samuel's theory)
A chemist draws a **textbook TS**: the 2D picture from a mechanism scheme, with forming and
breaking bonds as half bonds, delocalised bonds as 1.5, and the face or diastereomer chosen. One
press of lobile's **TS minimize** button turns it into a 3D structure, in seconds, that is very
close to the **DFT-optimised saddle point**. The holy grail: an **instant energy** for that
structure, so two competing drawings (major and minor diastereomer) show their energy difference,
and so the selectivity, in real time.

Tonight measures how true that is on 12 published total syntheses' selectivity-determining steps plus the 28
references already on hand, and improves the minimize button where it falls short. Every
failure goes into `docs/GAP-EVIDENCE.md`.

## Terms (used exactly this way in code, tables and the talk)
- **Textbook drawing:** what the user gives.
  - The graph: atoms and connectivity.
  - Float bond orders, fixed by rule rather than tuned per case:
    - forming and breaking bonds = 0.5;
    - other bonds rounded to 1, 1.5, 2 or 3;
    - a bond that is 1.5 in the TS (delocalised) = 1.5.
  - Stereo: R/S, E/Z, and the face (endo/exo, ax/eq, chair/boat).
  - Charge and multiplicity.
  - **No 3D coordinates.** It is the half-integer equivalent of a 2D ChemDraw scheme. The
    benchmark builds it from the published TS: the graph from rounded Wiberg orders; stereo and
    face read off the reference, as a chemist reads them off the paper's figure. The reference
    coordinates are then discarded.
- **lobile TS structure:** the output of pressing **TS minimize** on the drawing. It is a
  restrained minimum shaped like the TS, *not* a saddle point. The candidate minimize engines:
  - **M0 `quick_clean`** (as built today): bounds embedding with partial-bond targets, then GFN1
    with Pauling restraints on the half bonds.
  - **M1 `guided`:** embed several candidates, clean them, keep the best (today's
    `tsclean.guided_ts`, without its final saddle search).
  - **M2 partial-bond FF v0** (new tonight): no quantum chemistry, aiming for under 100 ms.
    Bond terms whose rest length and force constant follow the float order (Pauling:
    r = r₁ − c·ln n); angles that blend hybridisation by bond order; MMFF for the spectator
    parts; one approach-angle term.
  - **M3 = M2 then a short M0 polish**, if M2 alone falls short.
- **DFT TS:** the authors' published optimised first-order saddle at their level of theory. This
  is the reference structure and the reference ΔΔG‡.
- **Saddle refinement** (Sella from the lobile structure): secondary. It answers "does the button
  put you in the right basin", which is yesterday's metric, not the main claim.

## The measurements (in order of importance)
1. **Structure fidelity: lobile TS structure against DFT TS.**
   - Reaction-centre RMSD.
   - Error in each forming/breaking bond length.
   - Whole heavy-atom RMSD.
   - Right face (yes/no).
   - Wall time of the button.

   Success criterion, stated up front: core RMSD ≤ 0.25 Å and every forming bond within 0.15 Å.
2. **Instant energy and selectivity.** For each competing pair, ΔE = E(minor) − E(major), with the
   energy taken as either:
   - a GFN1 single point on each lobile TS structure (milliseconds: the real-time candidate), or
   - the GFN1 energy of the restrained minimum the button already reports.

   Compare with the paper's DFT ΔΔG‡ and the experimental ratio: is the sign right, the error in
   kcal/mol, and the rank correlation across all pairs. Report the same quantity at the DFT
   geometries too, which separates "wrong structure" from "wrong method". Labelled honestly:
   electronic GFN1 energy, gas phase, against Gibbs energy in the authors' solvent.
3. **Basin check (secondary):** Sella at GFN1 from the lobile structure. Does it reach the DFT
   saddle (1 imaginary, bonds within 0.20 Å)? This is the existing prepbench metric.

## Ground rules for the night
- **PC stays awake** (Samuel is installing Windows updates and rebooting first). The other Claude
  session must stay closed: it caused both OOMs.
- Nothing heavy on WSL. Locally, only one-process PDF text extraction, file copies, code edits,
  git and JSON summaries. All compute runs as garibaldi jobs (`--account=grads`, `shared`,
  `--time` and `--mem` set, ≤12 of my jobs at once, no `/scratch`, others' jobs untouched).
- Published material only; nothing goes to outside services.
- **Charge stays explicit:** from the SI's "0 1" line, a stated charge, or a counterion in the
  model. If the SI gives nothing, the entry is marked `charge: unconfirmed` and kept out of the
  headline numbers until Samuel confirms.
- `docs/NIGHT-LOG.md` gets a timestamped line per milestone and per failure. Commit on
  `overnight-viewer` after each phase.
- First action after resume: save a memory recording Samuel's definitions of drawing / lobile TS
  structure / DFT TS and the holy-grail claim, so later sessions frame the work the same way.

## Phase 0 (≈30 min): staging
Copy the papers' files from Downloads (read-only there) into `data/ts20/raw/<nn>-<name>/`.
Unzip the coordinate ZIPs (#2), clone `rinikerlab/glauconic_acid`, and fetch the
glauconic acid paper (open access).

## Phase 1 (≈2.5 h): SI → DFT TS reference set
New `benchmarks/ts20/extract_si.py`:
- pypdf text; coordinate blocks are ≥4 consecutive `El|Z x y z` lines, surviving page breaks.
- The label comes from the nearest heading. Energies (E, H, G, imaginary frequency), level of
  theory and the charge line come from the surrounding text. `.xyz` and ZIP files are parsed
  directly.
- Keep only TSs (an imaginary frequency or a TS label).
- Output: `data/ts20/<nn>/<label>.xyz`, `manifest.json` (provenance, page, charge plus its
  evidence string), and `refs.json` in prepbench's schema.
- I hand-check `pairs.json` (which TSs compete, which is major, the paper's ΔΔG‡ and ratio)
  against each paper's text.
- Forming/breaking bonds come from GFN1 Wiberg orders between 0.15 and 0.85, checked against the
  scheme; overrides go in `<label>.pairs`.
- Extraction failures (image-only or scanned SIs) are logged as gap evidence, never hand-typed.

## Phase 2 (≈1.5 h, overlaps Phase 1): textbook-drawing builder and the existing buttons
- `benchmarks/ts20/textbook.py` turns a DFT TS into a textbook drawing: graph, float orders by the
  rule, stereo and face labels. It keeps no coordinates; its output is a graph-only
  `Molecule` + stereo spec, the same object the editor would send.
- Run **M0 and M1** (no saddle search) on the 28 existing TSs and the 20 new ones, on garibaldi.
  Record measurements 1 and 2, timing included.
- Also fix the failing control found tonight. lobile's `sella_ts` from the DFT TS + 0.05 Å keeps
  8 of the 17 saddles raw Sella holds; the suspect is SCF restart in a reused tblite calculator.
  It only affects measurement 3. One test job compares a fresh calculator with the reused one;
  then fix `engines/tb.py` / `tsclean.sella_ts`, add a unit test, and rerun measurement 3.

## Phase 3 (≈3 h): partial-bond FF v0, the specialised minimize
Built in `src/lobile/tsff.py`, wired as a `/api/ts_minimize` engine choice alongside quick_clean:
- Energy:
  - MMFF94 (RDKit) for all non-partial terms, on a Kekulé-rounded graph;
  - plus partial bonds as Morse/harmonic terms, with rest length from Pauling at the drawn order
    and force constant scaling with the order;
  - plus angle terms at the reacting atoms that blend sp2/sp3 targets by the sum of drawn orders;
  - plus one approach-angle term (attack angle at the acceptor: Bürgi–Dunitz ≈107°, collinear
    for SN2 and H transfer).
- Constants: Pauling c and the angle and approach stiffnesses are fitted by a small least-squares
  fit to the **training half** (the 28 existing refs + 10 of the 20). Report on the **test half**
  (the other 10 of the 20), never on fitting data.
- Run as **M2**, and **M3** = M2 then 20 steps of M0 polish. Measure fidelity and time, plus
  instant energy from a GFN1 single point on the M2 structure.
- Decision rule for the morning: the button ships whichever engine has the best fidelity at
  under 1 s. The talk reports all of them.

## Phase 4 (≈1 h): prior art on the same measurements
EVB and SEAM (already built, `benchmarks/methods/evb_calc.py`) as minimize engines on the same
drawings, giving fidelity and ΔΔE. Plus the earlier ground-state methods (GFN2, AIMNet2,
ANI-2x) as the energy for measurement 2 where their elements allow. This turns the gap section
into one table: same drawings, same metrics, every method.

## Phase 5 (07:00–09:00): results and handoff
- `benchmarks/ts20/RESULTS.md`:
  - a per-reaction table;
  - per-engine fidelity (median core RMSD, bond error, % meeting the criterion, median time);
  - selectivity (sign accuracy, MAE, rank correlation against DFT and against experiment);
  - the basin check.

  The auto block in the gap log is updated from it.
- Draft figures (figure-style skill) in `figures/`:
  1. fidelity per engine (core RMSD strip plot, time on a second axis);
  2. instant ΔE against DFT ΔΔG‡ (parity, sign errors highlighted, experiment as colour);
  3. an overlay picture of one showcase TS: drawing, lobile structure, DFT TS.
- `docs/MORNING.md` (one page):
  - headline numbers;
  - whether the theory holds, and where it fails;
  - which engine the button should use;
  - what needs Samuel: unconfirmed charges, extraction failures, pairs I was unsure of;
  - a suggested story for the talk.
- Final commit; only my garibaldi jobs, all finished; job dirs kept in `~/claude-jobs/ts20/`.

## Out of scope tonight
Viewer and UI polish, the control-scheme plan items, OMol25/UMA, Q2MM, recomputing DFT for
papers without coordinates.

## Verification
- **Extractor:** atom counts match the SI. For #2, the PDF blocks equal the xyz ZIP. Every TS
  passes the electron-count/charge check and a GFN1 single point.
- **Textbook builder:** no coordinates leak. A test asserts that the drawing object has none, and
  that the M0 output is identical when the reference geometry is rotated or translated.
- **Fidelity sanity:** the DA pair gives core RMSD ≤ 0.1 Å with M0 (the known-good case).
- **Control fix:** DFT TS + 0.05 Å gets back to ≈17/17; `uv run pytest` green; `ruff` clean on
  `src`.
- **Honesty checks:**
  - every energy names its method and phase;
  - headline tables exclude unconfirmed-charge entries;
  - FF results are reported on the held-out half only.
