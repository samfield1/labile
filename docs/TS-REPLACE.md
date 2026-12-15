# Why the TS button has to be replaced, and Samuel's ideas for replacing it

Pinned 2026-12-15. Part 1 is what we know is wrong, with where each number comes from. Part 2 is
Samuel's own ideas, in his words where possible, not Claude's proposals. Nothing here is decided
except where marked.

The benchmark files referred to below were removed from `main` with the Python. They are on the
branch `desktop` (tag `desktop-2026-12-14`): `benchmarks/ts20/RESULTS.md`, `docs/GAP-EVIDENCE.md`,
and the length table `src/labile/web/vendor/tblite/tsparams.json`. Numbers marked *session* were
measured in the conversation of 2026-12-14 and are not saved in a results file.

## Part 1. What is wrong with the current system

The current GFN TS button: every partial bond (order < `PARTIAL_HI` = 0.85) is restrained at
`ts_length` = `TS_RATIO[pair] × (rcov_i + rcov_j)` (k = 30 eV/Å²) through a GFN1-xTB L-BFGS relax,
then a GFN2 single point. Label: "GFN2-xTB // GFN1-xTB restrained".

### 1. The output is not a transition state

- It is a **restrained minimum**, not a saddle point. No Hessian, no imaginary frequency, no check.
- *Session:* starting Sella from labile structures, it finds **some** first-order saddle 71/85
  times but the **right** saddle only 20/85.
- *Session:* GFN1 keeps the DFT saddle (Sella started at the DFT TS) in only 17/28 cases, so the
  xTB surface itself sometimes has no matching saddle.

### 2. The half-bond length table has no adequate data behind it

- *Session:* C–C, n = 65 DFT TSs, real forming-bond lengths span **1.97–3.17 Å**. One ratio for
  all of them: median error **0.19 Å**, 41/65 off by more than 0.15 Å.
- C–N comes entirely from the Boger cascade. N–N comes from one reaction family. **C–O has no
  training data.** Every other pair uses a default ratio (1.2822).
- The length ignores the drawn order (order-independent) and ignores everything about the
  molecule except the two elements. Early versus late TS (Hammond), asynchronicity and
  substituents cannot move it.
- Samuel's requirement (2026-12-14): "the bond angles need to be similar, and the bond lengths
  need to be quite good." A 0.2 Å typical error does not meet it.

### 3. Two incompatible lengths for one half bond (fixed 2026-12-15: one formula, see 9)

- The editor draws a partial bond on a Pauling curve, `r = r1 − c·ln n` with c = 0.50 below
  `PARTIAL_HI`: C–C at 0.5 → **1.85 Å**.
- Minimize and GFN TS restrain it at `ts_length`: C–C → **2.22 Å**.
- Result: the bond **jumps 0.37 Å** on Minimize. Neither number is backed by data.

### 4. Bond orders do not define a TS geometry

- *Session:* GFN2 Wiberg orders on the published DFT TS geometries, C–C forming bonds: range
  **0.00–0.46**, median 0.26, sd 0.14. Wiberg tracks length, so it is not an invariant that could
  pick a length.
- Pauling orders are a length formula fitted to ground states. There is no GFN order↔length
  relation to borrow.
- Samuel's concern (2026-12-14), confirmed: the "DFT bond order" system was built on Diels–Alder
  and aldol TSs and has nothing to say outside them.

### 5. The hackathon benchmark overstated the result

From `desktop:benchmarks/ts20/RESULTS.md`, 12 selectivity pairs, ΔΔG‡ sign right / MAE in kcal/mol:

| structure | energy | sign right | MAE |
|---|---|---|---|
| published DFT TS | GFN2 SP | 8/12 | 2.0 |
| **ceiling**: GFN1 restrained relax **started from the DFT TS** | GFN2 SP | **10/12** | 1.3 |
| ceiling relaxed at GFN2 instead | GFN2 SP | 8/12 | 1.7 |
| **the button, from a drawing** | GFN2 SP | **9/12** | **5.3** |

- The 10/12 headline is the ceiling: it starts in the DFT TS, in the authors' conformer.
  Reaction-centre RMSD 0.08 Å. It is not what a user gets from a drawing.
- The ceiling beats the published DFT TS itself (10/12 vs 8/12). With 12 pairs that difference is
  noise, and it should not have been read as signal.
- The drawings were made from rounded GFN1 Wiberg orders on the DFT TS, with every forming pair
  set to 0.5. That leaks the answer into the input.
- "GFN1 builds, GFN2 scores" rests on 10/12 vs 8/12 and core RMSD 0.08 vs 0.07 Å. It is
  unsupported, not established.

### 6. Conformer choice, and xTB cannot rank conformers

- From a drawing, large flexible TSs land in another conformer: heavy-atom RMSD about 2 Å, core
  0.4–1.2 Å (`RESULTS.md`, measurement 2).
- Adding the authors' own conformer to the candidate pool and letting xTB pick the lowest drops
  the ceiling's 10/12 to 6/12 (`RESULTS.md`). xTB energies cannot choose among conformers of a TS.
- Counter-ions drift because metal contacts are not drawn.

### 7. Smaller known defects

- `PARTIAL_LO = 0.15` flags some 1,3 interactions as partial bonds.
- No metals in any calibration data. GFN1/GFN2 on transition-metal TSs is untested here.

### 8. The force field leaves atoms unparameterised (found 2026-12-15)

- Minimize uses RDKit MMFF94, falling back to RDKit UFF. RDKit's UFF typer builds a label from
  element + hybridisation + charge; when the label is not in its table the atom silently gets **no
  parameters**, and our wasm wrapper (`tools/rdkit-wasm/labile_ext.cpp`, `UFF::constructForceField`)
  never checks.
- Probe (displace each atom 0.25 A, look for an energy rise) over 55 species: **Zn, Cu, Co, Pd, Pt,
  Rh, Ru, Ir** untyped in every case tried, plus ligands bound only to them (Cl on Pd/Pt/Ru, H on
  Rh); the O on iodine in PhI(OAc)2; terminal O- of nitro and sulfonate when UFF is the fallback.
  Organics, ions, S/P/Si/Se/Sn, B, Li, Mg, Al, Ti, Na, K, Cs were fine. Probe script:
  `/tmp/claude-1000/s/070845016952/scratchpad/probe/probe.test.ts` (scratch, may be gone).
- Samuel's Pd(OAc)2 (full Pd-O bonds): Minimize threw Pd ~275 A away and reported success. With
  half Pd-O bonds, the organic "two half bonds -> collinear" rule collapsed the acetates (Pd-O 0.7 A).
  Stopgap in place: Minimize refuses results with an atom moved > 5 A or two atoms < 0.5 A, and the
  organic approach-angle rules skip metals. Small failures (a ligand drifting) still pass silently.
- Pentavalent carbon (a TS drawing) fails the same way: RDKit sanitisation rejects it, hybridisation
  is undefined, UFF cannot type it.
- IQmol does not have this problem with the **same UFF parameters**: Open Babel types by element
  pattern (`atom [#46] Pd4+2`), so every atom is always parametrised. The bug is RDKit's strict typer
  plus our unchecked wrapper, not UFF.
- Options: (1) own lenient typing passed to RDKit UFF via an explicit parameter list (one wasm
  rebuild); (2) UFF in TypeScript with our typing, half bonds as native terms, MMFF94 kept for
  organics (Claude's recommendation); (3) GFN-FF compiled to wasm (whole periodic table, but takes
  topology from coordinates, so half bonds become restraints).

### 9. Half-bond lengths now come from UFF (2026-12-15, stopgap)

Samuel's idea, implemented: one formula for editor, Minimize and GFN TS (`engine/bondlength.ts`),
UFF's rest length r = (r_i + r_j)(1 - lam ln n) - rEN with lam = 0.1332 for n >= 1 and a refitted
lam below 1 (per pair for the 8 pairs in ts20, 0.485 for everything else; fit on pair medians in
`tools/bondlength/fit.py` because the per-TS reference geometries are no longer on disk). C-C
half bond between sp2 carbons 2.22 A, as the DFT median. Extrapolated pairs are long: Pd-C 2.76 A
(real CMD about 2.0-2.1), Pd-O 2.64 A. The fitted C-C lam (0.746) is 5-6x UFF's, i.e. a drawn TS
"0.5" is not a Pauling bond number. The geometry panel flags pairs outside the calibration.

## Part 2. Samuel's ideas for the replacement

In rough chronological order. Quotes are his.

### Fixed requirements (decided)

1. **The user draws the TS itself, with half bonds.** "This tool is meant for drawing the TS. You
   have more conformational control, and it fits with how we think. It also means that you just
   have to draw one thing instead of two." Not "yet another draw reactant, draw product, get TS".
   (2026-12-14)
2. **Half bonds are essential; float orders are not.** "I do not care about having float orders,
   but I care that we draw half bonds." (2026-12-14)
3. **The output must be a usable DFT starting structure.** "A user needs to be able to draw a
   molecule, make the half bonds, hit minimize, hit TS, and get at least a valid DFT input
   structure." And: "We need a structure that is close enough to the DFT TS that the DFT will get
   it. The bond angles need to be similar, and the bond lengths need to be quite good."
   (2026-12-14)
4. **Browser only, one code path, TypeScript.** Main is the WebAssembly app; the Python is parked
   on `desktop`. "Python was good for making a basic prototype, but it will be faster in the long
   run to edit it in TypeScript." (2026-12-14, done)
5. **The build must be reproducible** so the WebAssembly engines can be recompiled when the
   libraries update. (2026-12-15, done: pinned in `tools/`)

### Longer-standing aims (2026-12-12/13)

6. **Instant energy, the holy grail:** on the drawn-and-shaped TS, an energy fast enough that
   competing diastereomeric drawings show ΔE and the selectivity in real time.
7. **The ladder of theory:** how far down (force field → GFN restrained minimum → r2SCAN-3c single
   point) can you go and still reproduce the DFT TS and its ΔΔG‡. On 2026-12-13 he scoped the
   conformer problem out ("we are working on the ladder of theory problem").

### Ideas for the method (open)

8. **Go to the saddle point on xTB, starting from the drawing.** "We're just going to go to the
   saddle point on xTB. Except for the fact that we have to start from somewhere, and that
   somewhere would be the drawn half bond structure (we need a starting length, I guess Pauling?)
   and then we have to search along the correct frequency." He noted this "completely rewrites
   the actual theory of what [the program] does." (2026-12-14)
9. **Use the Berny algorithm** for the saddle search. "We will probably use the Berny algorithm."
   Whether drawing → saddle actually works is still to be measured. (2026-12-14)
10. **Look for existing fast xTB saddle tools** (he asked about Rowan) rather than assuming we
    must build one. (2026-12-14)
11. **A TS database lookup.** "What if we got that big database of public TS, and then we just fit
    user input into that table? Can we make each half bond represented by the graph of the
    molecule on each end of it, and then search the database for the most similar graph so that
    we get a TS match?" Wants it fast. (2026-12-15)
    - His hypothesis: about 176k reactions (RGD1) "should be enough to get pretty much everything
      anyone would care about". Open; the test is how many of our 87 synthesis TSs find a close
      match.
12. **The UniTS model** (Xu et al., *Nat. Commun.* 2026, 17:10254, doi 10.1038/s41467-026-77230-8),
    from the paper he brought in (2026-12-15). His questions: what its input is, and whether
    anyone could run it in the browser.
    - Input: 2D reactant graph (element, degree, charge, multiplicity, chirality, aromaticity,
      valence, H count, CIP; bond type, stereo, ring, conjugation) plus the indices of the
      reacting atoms. No 3D, no product. Labile's drawn half bonds already name the reacting
      atoms, and the drawing adds the conformer and face that UniTS samples at random.
    - Output: 3D TS guesses by diffusion, then DFT optimisation. Mean RMSD of one sample on their
      library: **1.07 Å**, so a starting guess, not a DFT-ready structure.
    - Data: UniTS-Lib, 4,391 TSs from 346 SI documents, 42 elements up to Au (Pd, Rh, Cu
      included), median about 50 atoms, all at B3LYP-D3(BJ)/def2-SVP (Gaussian 09) with frequency
      checks. Public on Figshare (doi 10.6084/m9.figshare.31338676) with the model weights; code at
      github.com/licheng-xu-echo/UniTS (Zenodo 10.5281/zenodo.20586870). It is also a far better
      lookup table and benchmark than RGD1 for synthesis chemistry.
    - Browser: not out of the box. EquiformerV2-style e3nn/PyTorch model; would need ONNX export
      and ONNX Runtime Web (WebGPU), plus the sampling loop rewritten in TypeScript. Step count and
      model size are not in the paper.

13. **Pauling on the force-field length, calibrated on the 87.** "We simply use the pauling
    equation, but calibrate it to the 87 DFTs that we currently have ... we can at least have *some*
    bond length for every partial bond", and "we can guesstimate that the same pauling modification
    that works for those bonds that were in the 87 will be okay-ish for the ones that weren't".
    (2026-12-15, implemented as a stopgap: Part 1, item 9.)
14. **Maybe drop UFF entirely**, after Minimize broke on Pd(OAc)2 while IQmol handles Pd and
    pentavalent carbon. (2026-12-15; open. Part 1, item 8: IQmol uses the same UFF parameters.)
15. **The engine underneath needs to be completely redone.** (2026-12-15)

### What he rejected

- A "draw reactant, draw product, get TS" workflow (see 1).
- Pausing or redesigning the TypeScript rewrite before it landed; port as-is first.
- A test based on whether DFT OptTS converges from our structure within a tolerance ("I don't
  trust that idea").
