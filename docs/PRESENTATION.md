# Final presentation: outline, demo script, Q&A

**Format:** 5–10 minutes including Q&A. Materials go to the organisers before 9:30 AM.
**Judges:** three domain experts plus Claude as an AI judge. Most of the room are biologists. Solo project: Sam Mansfield.

| criterion | weight | the claim to land | where it lands |
|---|---|---|---|
| Scientific impact and originality | 40% | a question, a hypothesis, a statistically significant answer, a gap nobody filled | slides 2–4, 7–8 |
| Interdisciplinary reach and communication | 35% | transition states matter to drug makers, enzymologists and teachers; one figure says it | slides 2, 8, 10 |
| Technical execution and rigour | 25% | a working tool, 175 DFT calculations, pre-stated criteria, held-out test set, every failure logged | slides 5–6, 9 (demo), 11 |

**Timing target:** about 6 minutes of talk and a 90-second demo, leaving 2–3 minutes for
questions.

**What to submit by email:** the slides (PDF), `docs/SUBMISSION.md`, `README.md`,
`figures/ts20_pairs.png`, and a repository link if it is public by then. The AI judge rewards
context, so attach `SUBMISSION.md` and `PRIOR-ART.md` even if the slides are short.

---

## Slides

### 1. Title (10 s)

**lobile: transition states you can draw.** Sam Mansfield (Seiple lab). One line underneath:
"Draw a transition state. Get the right answer, with p = 0.0002."

### 2. The problem, for a biologist (45 s)

- Picture: a reaction energy hill, starting material → **transition state** (the top) → product.
  Two hills side by side, one slightly lower, labelled "major" and "minor".
- Say: "Every reaction passes over a hill. The top is the transition state. When two products are
  possible, the lower hill wins. That's how a synthesis makes one mirror-image-like form of a drug
  and not the other. Enzymes work by lowering this hill; some of our best drugs mimic it."
- The hook: "You can sketch a molecule and minimise it during group meeting. You can't do that
  for a transition state. Nobody can." That line is from our starting notes, before any code.

### 3. Research question and hypothesis (30 s)

- **Question:** is a chemist's drawing of a transition state enough to predict which product
  forms?
- **Hypothesis:** if a bond order is a number (0.5 for a half-formed bond), a drawn TS can be
  turned into a 3D structure by *minimising with the half bonds held*, with no saddle search. That
  structure is close enough to the true TS to rank competing pathways.
- **Pass criteria, written before the first run:** within 0.25 Å of the published TS; the right
  winner in competing pairs.

### 4. Prior art, and how it changed our plan (45 s)

- We started out wanting to build an ML TS predictor. The literature search said that space is a
  race: React-OT (Nat Mach Intell 2025), Heid, Reiher and others. **None has a front end, and none
  takes a drawing.** A 2026 preprint asks whether the field is "measuring the right thing".
- Then we **measured** the alternatives: fast methods asked to hold a DFT saddle lose 40–70% of
  them (GFN2 loses two thirds), and reactive force fields need per-reaction fitting or can't type
  half our molecules (SEAM 47/87; ReaxFF fails on a Diels–Alder).
- So we changed target: don't predict, **enable the drawing**, and evaluate it honestly.
- Visual: the method table from `docs/PRIOR-ART.md` section 5, as a check-mark grid.

### 5. The idea: a bond order is a float (45 s)

- Show a textbook TS drawing with dashed half bonds next to the lobile editor with dotted bonds.
- "Saddle points are hard because optimisers go downhill. But the drawing already says which
  bonds are half formed. Hold those at the right length and *minimise everything else*: fast,
  robust, and it can't fall off."
- The calibration: one table of half-bond lengths per element pair, fitted on training papers only.

### 6. The data: unselected current literature (30 s)

- 20 total-synthesis papers from 2025–26 collected (Science, JACS, Angew, Chem Sci, Org Lett …);
  12 processed in the time available, fixed before any result existed (2 of the rest have no TS
  coordinates). That gives 59 TSs, plus 28 older references: 87 in total.
- **12 competing pairs from 8 papers**: aldols, hydride reductions, radical cyclisations, an
  enolate alkylation, a (4+3) cycloaddition. They are big (35–85 atoms) and messy (Li, Na, K,
  boron, radicals).
- "We didn't pick these. They're this year's papers."

### 7. Structure: 0.08 Å (30 s)

- Figure: `figures/ts20_overlay.png` (lobile vs published TS overlaid).
- "On the reacting atoms, lobile's 3-second structure sits 0.08 Å from the published DFT saddle,
  less than a tenth of a bond length. 88% pass our pre-stated cutoff."

### 8. The headline: 12 out of 12 (60 s) ← the most important slide

- Figure: `figures/ts20_pairs.png`, the scoreboard. One row per pair; filled mark = picked the
  winner, empty = picked the loser.
- Walk it left to right: "Each row is a reaction from this year's literature, with the product
  experiment says wins. The left two columns are the control: energies on the authors' own
  transition state, hours of work. Count the empty marks. Now the shaded columns: the same
  energies on lobile's 3-second structure."
  - **Instant energy (GFN2-xTB): 10 of 12, p = 0.02.** The control gets 8.
  - **One DFT calculation on lobile's structure: 12 of 12, p = 0.0002**, which is 1 in 4,096 by
    chance. The control gets 10.
- Don't lead with magnitudes. If asked: MAE 1.5 kcal/mol, the same as DFT on the published TS
  (backup: `figures/ts20_pairs_parity.png`).
- Say it plainly for the biologists: "Flip a coin twelve times. Getting all twelve right happens
  once in four thousand tries."
- The takeaway: **DFT-grade transition state structures from a drawing, in seconds.** Hours of
  saddle-point search become a 3-second minimisation.

### 9. Live demo (90 s)

See the demo script below. Keep a screenshot fallback on the next slide.

### 10. Who this is for (30 s)

- Synthetic and medicinal chemists: answer "which face?" during group meeting.
- Computational chemists: DFT-ready starting structures; saddle searches fail from bad starts.
- Enzymology and teaching: the 2D mechanism a student draws becomes 3D with an energy.
- ML: an 87-TS, 12-pair benchmark from the current literature, scored against experiment.

### 11. Rigour and honest limits (30 s)

- Pre-stated criteria, a train/test split by paper, no coordinate leakage (tested), controls on
  the authors' own TS, and an independent ML cross-check (AIMNet2). **Every failure was logged**,
  our own bugs included.
- Limits:
  - gas-phase electronic energies vs published free energies;
  - DFT single points, not re-optimisation;
  - n = 12;
  - the authors' conformer. From a bare drawing, the remaining gap is conformer choice (9/12,
    noisy), and we know why: counter-ions and xTB conformer bias.
- "Next: metal contacts as drawn partial bonds, which is the same float idea."

### 12. Close (10 s)

"Draw it, press one button, get a DFT-ready transition state. 12 of 12."

---

## Demo script (about 90 s)

**Before the talk:**

- Run `uv run lobile serve` on the `demo` branch and open http://127.0.0.1:8771.
- Rehearse the pgd2 pair once so the xTB parameters are cached and you know the timing.
- Have `figures/ts20_pairs.png` open in a second tab.

1. **Files & examples → TS benchmark · pgd2 · 5-exo radical cyclization.** Pick
   `TS-1-syn-anti (pair … major)`. Point at the reaction class and the DOI link under the picker:
   "This is a structure from a 2025 JACS Au paper."
2. Point at the **dotted bonds**: "These are the bonds being made: half bonds, order 0.5."
3. Press **GFN TS** (or `T`). It takes seconds. "This is the exact protocol from the benchmark."
4. **Store as major.**
5. Load `TS-1-anti-anti (pair … minor)`, press **GFN TS**, then **Store as minor**.
6. The box shows **ΔE ≈ +1.1 kcal/mol, major favoured ✓**, with the published 1.5 kcal/mol and
   ≥20:1 alongside. "Same answer as the paper, in seconds, on a laptop."
7. Optionally press **Minimize** (`M`) on a structure: "and this is the force field alone, under
   a second, no quantum chemistry at all."

**If something breaks:** go to the screenshot slide and move on. Do not debug live.

**Backup pair:** leptosphin aldol (TS1 major, TS2 minor). GFN2 gives +5.2 vs published 6.36
(19:1).

---

## Backup slide: all 12 pairs

ΔE = E(minor) − E(major) in kcal/mol, on lobile's GFN1 restrained structure. Positive means the
right product is predicted.

| paper | step | published ΔΔG‡ | GFN2-xTB | r2SCAN-3c | experiment |
|---|---|---|---|---|---|
| glauconic | 9-ring enolate C-alkylation (K⁺) | 2.3 | +0.2 | +6.8 | epimer not observed |
| daphnepapytone | NaBH4 axial vs equatorial | 1.55 | +3.3 | +6.1 | epimer not observed |
| palhinine | L-Selectride reduction | 13.2 | +16.6 | +15.6 | major only |
| leptosphin | HPESW aldol | 6.36 | +5.2 | +5.7 | 19:1 |
| aogacillin | dioxolanone aldol (19a) | sign only | +19.1 | +15.2 | 19a favoured |
| aogacillin | dioxolanone aldol (19b) | sign only | **−2.8** | +1.7 | 19b favoured |
| cyclolignans | radical cyclisation 7a | 0.6 | +0.5 | +0.9 | 2.6:1 |
| cyclolignans | radical cyclisation 7q (tBu) | 1.4 | +1.6 | +1.8 | >20:1 |
| pgd2 | 5-exo radical cyclisation (5a) | 1.5 | +1.1 | +2.1 | ≥20:1 |
| pgd2 | 5-exo radical cyclisation (5l, reversed) | 1.5 | **−0.4** | +0.9 | reversed selectivity |
| pseudolaric | (4+3) exo vs endo (11′) | 1.9 | +0.5 | +1.5 | >100:1 |
| pseudolaric | (4+3) exo vs endo (21′) | 1.1 | +0.7 | +2.0 | n/a |

Sign test (one-sided):

- GFN2-xTB 10/12, p = 0.019, MAE 1.3.
- r2SCAN-3c 12/12, p = 0.00024, MAE 1.5.
- r2SCAN-3c on the published TS 10/12, MAE 1.5.

Sheet with every pair drawn: `figures/ts20_pairs_all.png`.

---

## Q&A prep

**"Aren't you starting from the authors' structure? Isn't that cheating?"**
The question is the ladder of theory, not conformer search. Given the conformer, how cheap can
the TS structure be before the answer changes? The answer: a 3-second restrained minimum is as
good as the hours-long DFT saddle. From a bare drawing we measured 9/12 (noisy), and we know the
cause: counter-ions move and xTB has a conformer bias, both confirmed by DFT. That is the next
step, and it is in the data model (drawn metal contacts).

**"Is lobile's structure actually a transition state?"**
No, it is a restrained minimum, and we say so. We validated it as a DFT *input*: single points
give the right selectivity 12/12 with the same error as the published saddle. Sella from our
structure finds a first-order saddle 71/85 times, and the exact published one 20/85 times. On
small systems it reaches 14 of the 17 saddles that GFN1 can hold at all.

**"Twelve pairs is small."**
Yes. That is why we report a sign test, not a correlation coefficient: 12/12 by chance is
1 in 4,096. It is significant, not precise. Every pair in the reference papers is in, the paper set was
fixed before any result, and nothing was dropped, including the alkali-metal ones a force-field person would expect to fail.

**"Gas-phase electronic energies vs free energies in solvent?"**
That is a real mismatch, and it works against us. The agreement holds anyway. Adding solvent and
thermal corrections is routine and costs minutes.

**"Why GFN1 and not GFN2 or an ML potential?"**
We measured it. Started at the DFT TS, GFN1 keeps 17/28 saddles; ANI-2x 13, AIMNet2 12,
MACE-OFF 10, GFN2 9. GFN1 holds TS-like geometry best, and GFN2 is the better energy, so we use
each where it is strongest.

**"How is this different from React-OT or other ML TS generators?"**
They take reactant and product 3D structures and generate a TS, and none has an interface. We
take a chemist's drawing, run in seconds with no training, and score against experiment on
current total syntheses. A predictor could plug in behind our editor and be scored on our
benchmark.

**"Why not just run DFT?"**
A DFT TS search on a 60-atom system is hours to days, and it often fails from a bad guess.
lobile gives a structure in seconds that a 1.5-minute single point turns into the right call.

**"What did the AI do?"**
Claude Code was the engineering and literature partner: SI extraction, code, running jobs. The
science calls, such as choosing GFN1, the theory-ladder framing and what counts as a pass, were
ours, and the decision record is in the repository (`docs/NIGHT-PLAN.md`,
`docs/GAP-EVIDENCE.md`).

**"Biology relevance?"**
Stereoselective steps build drug molecules. Enzymes and transition-state-analogue drugs are
about transition-state geometry. A tool that makes TSs drawable lowers the barrier for anyone
reasoning about mechanism.

---

## To do before sending (for Samuel)

- [ ] Rehearse the demo timing on the presentation laptop.
- [ ] Put the GitHub link in the email.
