# lobile

3D structure prep, fast energies, and live frontier orbitals, with **partial bonds as a first
class feature**. This is Idea 1 from the hackathon bag. Name is lobe plus labile.

**Read `docs/PREP.md` first** (a symlink to `~/claude-chemistry/docs/PREP.md`). It carries the
hackathon context: event, team, verified AWS and Bedrock state, the idea set with its prior-art
ranking, and the data handling rules. `docs/ideas/` symlinks the live idea documents.

## Session memory does not follow you here

Claude Code namespaces its memory by working directory, so a session started in this repo gets an
empty memory and will not see the notes written while working in `~/claude-lab`. Those live in
`~/.claude/projects/-home-smansfield-claude-lab/memory/` with an index at `MEMORY.md`. Read that
index directly when context seems missing. The entries that matter here are the hackathon project
note, SciQuest, Signals ELN access, and the PDF to ChemDraw toolkit. This file plus `docs/PREP.md`
are meant to carry everything a cold start needs; if you find a gap, write it into one of them
rather than relying on memory to fill it.

## Who you are working with

Samuel Mansfield, Scripps chemistry grad student in the Seiple lab, advanced programmer, daily
Linux. Be direct and technical. Lead with the answer. Separate fact from inference. He has twice
called out burning tokens on unnecessary agent swarms, so work serially unless parallel pays.

## The three commitments

These are the design, not preferences. Changing one changes the project.

1. **A bond order is a float.** There is no integer bond type in `bonds.py` and none should
   appear. A transition state is a bond at 0.42 and another at 0.61. If a new feature needs
   single/double/triple, it is working at the wrong layer.
2. **Orbitals are tracked, not indexed.** "HOMO" is a position in a sorted eigenvalue list, and
   that position changes hands at an avoided crossing while the orbital varies smoothly. Follow
   maximum overlap (`orbitals.follow`) and pin the phase (`orbitals.phase_align`). Any viewer
   that indexes by number will show lobes flipping colour for no physical reason.
3. **Preparation is the product, not a prerequisite.** The quantum chemistry takes seconds. The
   half hour goes to drawing the molecule and getting the charge right. `prep.py` is where the
   user-visible win is.

## Layout

- `src/lobile/bonds.py` — `Bond`, `BondTable`. Partial-bond classification, and `changing()`,
  which reads the reaction coordinate off the electrons rather than off atom motion.
- `src/lobile/prep.py` — SMILES, mol/sdf, CDXML to 3D with charge and multiplicity.
- `src/lobile/engines/xtb.py` — the GFN2 driver. Per-call work directories under `runs/`,
  because shared xtb restart files are the classic way to corrupt a parallel run.
- `src/lobile/orbitals.py` — Molden parsing, frontier selection, phase alignment, tracking.
- `src/lobile/__main__.py` — `lobile energy | bonds | compare | orbitals`.
- `tests/` — 29 tests. The xtb ones skip automatically when xtb is absent.

## Environment

uv project, Python 3.13. `uv sync`, `uv run pytest`, `uv run ruff check .`, `uv run lobile ...`.
`xtb` and `crest` are installed at `/usr/local/bin`. There is no GPU on this machine, and no
psi4, orca, pyscf or openbabel; do not write code that assumes them without installing first.

## Conventions

- **Say which level of theory produced a number.** An energy without a method is not a result.
  Relative energies go through `XtbResult.relative_to`, which returns kcal/mol and only means
  anything within one method.
- **Charge is explicit, never inferred from a filename or guessed.** It is the most common silent
  error in the whole pipeline.
- Every calculation gets its own directory. Never run two xtb calls in one cwd.
- Numerical conventions (`NOISE_FLOOR`, `PARTIAL_LO`, `PARTIAL_HI`) live at the top of
  `bonds.py` with the reasoning attached. They are conventions, so when one changes a reported
  result, say so rather than letting the number move silently.
- When a method is a proxy for the real quantity, the docstring says so and says what the real
  one is. `overlap_matrix` is the current example.

## Status and known gaps (updated 2026-12-13)

Built: the browser editor (`lobile serve`, three.js, float bonds drawn dotted), the partial-bond
force field and TS minimize (`tsff.py`), the GFN1 restrained relax with calibrated half bonds
(`tsclean.py`), in-process tblite, tracked orbitals from the `[GTO]` block, and the 87-TS
benchmark (`benchmarks/ts20/`). The headline result and its caveats live in
`benchmarks/ts20/RESULTS.md` and `docs/SUBMISSION.md`; quote numbers from there, not from memory.
The `demo` branch hides everything except Minimize, GFN TS and the major/minor box
(`web/features.json`).

Gaps, roughly in value order:

- **Conformer choice from a bare drawing.** Big flexible TSs land in other conformers (9/12,
  noisy). Counter-ions move because metal contacts are not drawn; next step is drawn metal
  contacts as float bonds, plus r2SCAN-3c rescoring of the last few candidates.
- **No structure-from-image.** `prep.from_image` raises with the candidates named (MolScribe,
  DECIMER). CDXML works today.
- **Orbital overlap is a proxy** (identity for `S`). Good between adjacent frames only.
- **No fragment-orbital mixing, no NBO E(2), no EDA-NOCV.**
- `PARTIAL_LO = 0.15` flags some 1,3 interactions as partial bonds.

## Related

Idea 1 in `~/hackathon-winter-2026/ideas/IDEAS-BAG.md`. The prior-art pass
(`PRIOR-ART-REPORT.md`) corrected the original plan: the transition state *predictor* space is
crowded (React-OT, Duan, Heid, Reiher), and the opening is the viewer and evaluation layer. Build
the interaction surface; borrow somebody else's predictor.

Sibling repo `~/claude-chemistry` is the agent harness. If lobile grows tools worth exposing to
an agent, they belong there as an MCP server rather than duplicated here.
