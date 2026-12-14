# lobile: transition states you can draw

**Scripps AI × Science Hackathon, December 11–14, 2026.**
Sam Mansfield, Seiple lab, Scripps Research.

> **In one sentence.** A chemist draws a transition state the way it appears in a textbook, with
> half bonds, and in seconds lobile returns a 3D structure that a single DFT calculation turns
> into the right selectivity call for **12 of 12** competing pairs taken from 2025–26 total
> syntheses (**p = 0.0002**). Even without the DFT step, the instant semiempirical energy gets
> **10 of 12** (p = 0.02).

This document is organised by the judging criteria. Every number in it traces to a file in this
repository: the generated tables in `benchmarks/ts20/RESULTS.md`, which come from the raw results
in `benchmarks/ts20/results/` and `benchmarks/ts20/dftsp/`.

---

## Summary for a non-chemist

Every chemical reaction passes through a **transition state**: the highest-energy, least stable
arrangement of atoms on the way from starting material to product. It exists for about a
femtosecond and cannot be isolated, but its energy decides everything that matters about a
reaction: how fast it goes, and **which of several possible products forms**.

That second point matters a great deal for medicine. A drug is usually one specific 3D
arrangement of its atoms out of several possible, and the wrong one can be inactive or harmful.
When a chemist builds a complex molecule, a natural product or a drug candidate, each step that
sets 3D shape is a competition between two transition states. The lower one wins. Biology works
the same way: enzymes catalyse reactions by stabilising transition states, and some of the most
effective drugs (transition-state-analogue inhibitors) work by imitating one.

Chemists can compute transition states, but slowly. A typical density functional theory (DFT)
search takes hours to days on a cluster, and the search often fails. What a chemist actually has
in hand is a drawing.

**lobile asks whether the drawing is enough.**

---

## 1. Scientific impact and originality (40%)

### The research question

The question came from a practical frustration, written in the project's starting notes before
any code:

> "You can sketch a molecule in IQmol and have a ground state during a group meeting. You cannot
> do that for a transition state. Nobody can."
> (my hackathon ideas notes, Idea 1, written before any code)

My goals for the weekend, from the printed one-pager:

1. *Do science.* Answer a question or create something enabling, not just cool software.
2. Take full advantage of compute.
3. Chemistry is the centrepiece.
4. Work in a data-rich regime, curating the data or generating our own.

This became a testable hypothesis:

> **Hypothesis.** A transition state drawn as a 2D textbook structure, with forming and breaking
> bonds as fractional bond orders, contains enough information to produce a 3D structure close to
> the true DFT saddle point. The energy of that structure, computed in seconds, is enough to
> predict which diastereomer a reaction gives.

Two quantities test it, defined before any engine ran (`docs/NIGHT-PLAN.md`):

- **Structure fidelity:** RMSD of lobile's structure from the published DFT TS on the reacting
  atoms. Pass criterion: ≤ 0.25 Å, with every forming bond within 0.15 Å.
- **Selectivity:** for each competing pair, the sign and size of ΔE = E(minor) − E(major),
  compared with the authors' DFT ΔΔG‡ and the experimental ratio.

### The key idea: a partial bond is a float, so a transition state is a restrained minimum

Saddle points are hard to find because optimisers are built to go downhill. Our observation is
that a chemist's drawing already says *which* bonds are half formed. If a bond order is a float
(0.5 forming, 0.5 breaking, 1.5 delocalised), then each partial bond can be held at a length
fixed by its order. The rest of the molecule can then simply be **minimised**, and that
minimisation is fast, robust, and cannot fall off a saddle.

This is the project's central design choice. It runs through the whole code (`src/lobile/bonds.py`
has no integer bond type) and the user interface (partial bonds are drawn dotted).

### The result

87 published DFT transition states were collected:

- **59 from 12 total syntheses published in 2025–26.** 20 recent papers with computed
  selectivity-determining TSs were collected (Science, JACS, JACS Au, Angewandte, Chem Sci,
  Org Lett, JOC). In the time available, 12 were processed into references: 2 of the 20 publish
  no TS coordinates, and the other 6 were not reached overnight. The 12 were fixed before any
  lobile result existed (night log, 22:25), so no paper was dropped for doing badly. Adding the
  remaining papers is straightforward future work.
- **28 older references:** 26 from the Boger/Houk tetrazine cascade
  (doi:10.1021/jacs.2c03726) and 2 in-house Diels–Alder TSs.

Among them are **12 competing diastereomeric pairs from 8 papers**: aldols, hydride reductions,
radical cyclisations, an enolate alkylation, and a (4+3) cycloaddition. In each pair, experiment
says which product forms.

**Structure.** A GFN1-xTB minimum with the half bonds restrained to calibrated lengths takes about
3 s. On the reacting atoms it sits **0.08 Å** from the published DFT saddle (median, n = 85), and
0.13 Å over all heavy atoms; 88% pass the pre-stated 0.25 Å criterion.

**Selectivity: the question is the sign.** For each pair, does the energy pick the product that
experiment says wins? Pairs right out of 12 (one-sided sign test against coin flipping), with
lobile's structure built from the authors' conformer:

| energy | on the authors' published DFT TS (hours of saddle search) | on lobile's structure (3 s) |
|---|---|---|
| GFN2-xTB single point (instant) | 8/12 (p = 0.19) | **10/12 (p = 0.02)** |
| r2SCAN-3c DFT single point (~1.5 min) | 10/12 (p = 0.02) | **12/12 (p = 0.0002)** |

How to read the table:

- The p-value asks how often a coin flip would do this well: 12/12 by chance is 1 in 4,096.
- The left column is the control: the same energy methods on the authors' own saddle point.
  lobile's 3-second structure does at least as well with both methods, and is the only
  structure on which DFT gets every pair.
- Magnitudes agree too, which is secondary to the sign: MAE vs the published ΔΔG‡ (10 numeric
  pairs) is 1.5 kcal/mol at r2SCAN-3c on both lobile's and the published structure, and 1.3
  (lobile) vs 2.0 (published) at GFN2-xTB.
- The two misses at GFN2 (aogacillin 19b and pgd2 5l) are fixed by the DFT single point. The two
  alkali-metal pairs (K⁺, Na⁺) are overestimated but keep the right sign.
- Most published ΔΔG‡ values lie between 0.6 and 2.3 kcal/mol, about the size of a semiempirical
  error bar. Getting the sign right on these is a hard test.

Figure: `figures/ts20_pairs.png` (scoreboard: one row per pair, filled = right winner, plus two
pairs drawn). The magnitude view is `figures/ts20_pairs_parity.png`.
All twelve pairs: `figures/ts20_pairs_all.png`.

### Why it is original

- **The TS *predictor* space is crowded. The interaction and evaluation layer is not.** We found
  this ourselves and changed course because of it; see `docs/PRIOR-ART.md`. React-OT
  (Duan/Kulik, *Nat Mach Intell* 2025), Zhao et al. (*Adv Sci* 2025), Heid and co-workers
  (*Digital Discovery* 2025) and Eckhoff & Reiher (*JCTC* 2025) all generate TSs from reactant and
  product structures, and **none has an interactive front end**. Viewers such as VMD, ISOLDE,
  GaussView and IQmol post-process finished calculations, and **none lets you draw a TS**.
- **Fractional bond order as the data model**, not a rendering trick: the drawing, the force
  field, the restraints and the display all carry the same float.
- **A benchmark of the kind the field is asking for.** The field has started to question its own
  metrics: a 2026 ChemRxiv preprint is titled *"Are we measuring the right thing? Evaluation
  practice for machine-learned transition states and reaction barriers"*
  (doi:10.26434/chemrxiv.15009215). Our benchmark is scored against the quantity a synthetic
  chemist cares about (which product forms, checked against experiment), on **unselected,
  current, total-synthesis-scale** systems (35–85 atoms, Li/Na/K/B reagents, radicals).
- **A new result about the ladder of theory.** For selectivity questions, a seconds-cheap
  restrained structure can replace the expensive DFT saddle search without losing accuracy at the
  DFT single-point level. Hours of saddle optimisation become a 3 s minimisation plus one
  single point.

### Impact

- **For the synthetic chemist.** "Which face does the hydride come from?" currently means an
  overnight DFT job, if anyone runs it at all. lobile answers it during the group meeting, then
  gives a DFT-ready structure for the paper.
- **For computational chemistry.** TS optimisations fail mostly because of bad starting
  geometries. A 0.08 Å starting structure is the best possible input to a saddle search; the
  basin-check data show where that holds.
- **For ML.** The benchmark (87 TSs, 12 pairs, ΔΔG‡ plus experiment, extraction code included) is
  a reusable test set built from the current literature.

---

## 2. Interdisciplinary reach and communication (35%)

### Who it is for

| field | why a transition state matters to them | what lobile gives |
|---|---|---|
| Synthetic and medicinal chemistry | stereoselectivity decides which drug isomer is made | draw both TSs, read the energy difference |
| Chemical biology and enzymology | enzymes work by stabilising TSs; TS-analogue inhibitors are a drug class | a fast way to build and look at TS geometry |
| Computational chemistry | saddle searches fail from bad starts | DFT-ready structures, a test set, an honest map of failure modes |
| Teaching | students learn mechanisms as 2D drawings with dashed bonds | the same drawing, turned into 3D and an energy |
| ML for chemistry | needs fair, chemically meaningful benchmarks | 87 TSs and 12 selectivity pairs with experiment |

### Disciplines combined

- **Organic chemistry:** reaction mechanisms, stereochemistry, reading 20 total-synthesis papers.
- **Quantum chemistry:** GFN1/GFN2-xTB, r2SCAN-3c DFT (ORCA 6.1), saddle refinement (Sella).
- **Force-field design:** a new partial-bond force field (bond length set by fractional order, via
  the Pauling relation), with hybridisation-blended angles.
- **Statistics:** pre-registered pass criteria, a paper-level train/test split, sign tests.
- **Data engineering:** automatic extraction of coordinates from SI PDFs, with a log of the ways
  journals make this hard.
- **Software and human-computer interaction:** a browser 3D editor where the user draws and
  edits bonds as floats.
- **High-performance and cloud computing:** AWS EC2 (m8azn) and the Scripps garibaldi cluster.
- **AI as a research collaborator:** built with Claude Code, which did literature triage, SI
  extraction and code. The science decisions (GFN1 over GFN2, the theory-ladder framing, what
  counts as success) were made by the team, and the record of them is in the repo.

### How we communicate it

- One figure says it: `figures/ts20_pairs.png` shows twelve pairs, the predicted vs published
  energy difference, and which side of zero each lands on.
- One button in the demo, the same one the benchmark used.
- A plain-language summary at the top of this document, and in the talk.

---

## 3. Technical execution and rigour (25%)

### What was built in four days

- **A browser 3D molecular editor** (`src/lobile/web/`, about 3k lines of JS) with float bond
  orders, dotted partial bonds, and an examples picker holding all 87 benchmark TSs with DOI and
  reaction class. The demo shows two buttons and a major/minor selectivity box.
- **A partial-bond force field** (`src/lobile/tsff.py`): TS-shaped structures in 0.35 s with no
  quantum chemistry. It includes a spectator-topology guard, which fixed one real failure: the
  palhinine ΔE went from 2.7 to 13.3 kcal/mol against DFT 13.2.
- **A GFN1 restrained relax** with calibrated half-bond lengths (`src/lobile/tsclean.py`).
- **In-process tblite** (GFN1/GFN2), plus Molden/GTO orbital evaluation with overlap tracking and
  phase pinning.
- **The ts20 benchmark pipeline** (`benchmarks/ts20/`): SI PDF extraction, the drawing builder,
  five TS engines plus prior art, the Sella basin check, the DFT single-point workflow, and the
  figures.
- **About 4.8k lines of Python in `src/`; 29 tests** (`uv run pytest`). `ruff` is clean on `src/`
  and `tests/`.

### Compute

- **175 r2SCAN-3c single points** (ORCA 6.1) on garibaldi.
- The xTB benchmark engines and conformer searches (CREST) ran on AWS EC2 m8azn, which we measured
  at 4.3× faster per core than the cluster for this workload. Every instance carried a
  self-termination timer and was shut down after use.
- The AIMNet2 rescoring was an independent ML check.

### Rigour: how we tried to fool ourselves and failed

1. **Pass criteria were written before the first run**, in `docs/NIGHT-PLAN.md`: core
   RMSD ≤ 0.25 Å, forming bonds within 0.15 Å.
2. **Train/test split by paper, fixed before any engine ran.** The only fitted quantity is the
   half-bond length table (`benchmarks/ts20/calib.json`), fitted on the training papers.
3. **No coordinate leakage.** The drawing is built from the reference by rule (rounded bond
   orders, 0.5 for forming bonds, stereo tags). A test checks that the output is invariant when
   the reference is rotated or translated.
4. **Unselected data.** The 12 pairs are every competing pair in the 12 reference papers, and the
   paper set was fixed before any result. The awkward ones (K⁺ and Na⁺ counter-ions, Li enolates, a borohydride) are counted.
5. **Controls on the same pairs:** the same energy methods on the authors' own DFT TS. GFN2 there
   gets 8/12, so the 10/12 on lobile's structure is not inherited from the published geometry.
6. **An independent method check.** AIMNet2 and GFN2 agree on conformer ranking one for one, which
   is why we did not claim "xTB ranks conformers wrongly" until DFT settled it.
7. **Every failure is logged** with date, method and raw-data path (`docs/GAP-EVIDENCE.md`). That
   includes our own bugs: open-shell Wiberg orders, partial bonds dropped between fragments, and
   uncalibrated half bonds coming out 0.3–0.4 Å short.
8. **Run-to-run variation measured:** the same engine on two machines gave MAE 5.3 vs 6.1, so MAE
   differences under 1 kcal/mol are treated as noise.
9. **Wording checked against the data.** The structure *matches* the published TS at r2SCAN-3c. It
   does not beat it: the 12/12 vs 10/12 difference rests on ΔE values near 1 kcal/mol.

### Limits, stated plainly

- **Electronic energies, gas phase.** The published values are free energies in solvent. The
  agreement holds despite this, but it is a known gap.
- **Single points, not re-optimisation.** We show lobile's structures are DFT-ready inputs that
  give the right energies. We do not claim each is a converged saddle point. From lobile's
  structure, Sella reaches the exact DFT saddle in 20/85 cases, and in 71/85 it finds *a*
  first-order saddle (`RESULTS.md`, measurement 3).
- **n = 12 pairs** from 8 papers. The sign test says the signal is real, not how large the error
  bars are.
- **The conformer comes from the authors.** That is deliberate: the question is the ladder of
  theory, not conformer search. From a drawing with no 3D input, the button reaches 9/12 (p = 0.07)
  with a noisy 5 kcal/mol MAE, because big flexible TSs land in other conformers. The DFT single
  points diagnose why: counter-ions move, and xTB is biased in conformer ranking. Both fixes are
  concrete (`RESULTS.md`, "Search or method?").

---

## 4. What comes next

1. **Metal contacts as drawn float bonds** (Li···O at 0.25). This addresses the counter-ion
   failures directly, inside the same data model.
2. **r2SCAN-3c rescoring of the last 3–5 candidates** from a conformer pool. On our data, in a
   pool of the authors' conformer plus CREST conformers, an r2SCAN-3c pick keeps 9/12 where a
   GFN2 pick drops to 6/12.
3. **Re-enable the orbital views** for the demo: tracked frontier orbitals along the path, and
   per-atom orbital amplitude. This was the original vision in Idea 1; it is built on the
   `overnight-viewer` branch and hidden in the demo for focus.
4. **Plug in a published predictor** (React-OT and similar) behind the same editor, and score it
   on this benchmark.
5. **Release the benchmark** (87 TSs, 12 pairs, DOIs, extraction code) as a test set.

---

## Where to look

- `README.md`: overview and quick start.
- `docs/PRIOR-ART.md`: prior-art analysis, with our measurements of existing methods.
- `benchmarks/ts20/RESULTS.md`: every table, generated from raw results.
- `docs/GAP-EVIDENCE.md`: the failure log.
- `docs/NIGHT-PLAN.md`: the pre-stated plan and pass criteria.
- `figures/`: `ts20_pairs.png`, `ts20_pairs_all.png`, `ts20_fidelity.png`, `ts20_overlay.png`,
  `ts20_selectivity.png`.
- `data/ts20/`: references, pairs and paper DOIs.
