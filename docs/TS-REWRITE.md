# labile TypeScript rewrite: plan and status

Branch `ts-rewrite` (worktree `~/labile-ts`), from main at 6227527. Goal: one code path,
TypeScript only, static site at https://samfield1.github.io/labile/ (talk stays at /labile/talk/).
The Python desktop version is parked on branch `desktop` / tag `desktop-2026-12-14` and is the
numerical reference: every engine module is tested in vitest against JSON goldens written by
Python generators in `tools/goldens/`.

The project commitments carry over unchanged: bond orders are floats; orbitals are tracked by
maximum overlap with phase alignment, never indexed; every energy states its level of theory;
charge is explicit and never guessed.

## Layout

```
app/                        Vite root (vite.config.ts at repo root; base path /labile/ for Pages)
  index.html, style.css
  public/                   copied verbatim: examples/, features.json, favicons, logo/mark
  src/main.ts               UI entry (was web/js/app.js)
  src/ui/...                UI modules (core, viewer, session, menu, dialog, groups, export, tools/, controls/)
  src/api.ts                THE seam: post(path, body) and job(op, body, onMsg), now to Web Workers
  src/worker/compute.worker.ts   module worker; dispatches to engine/handlers.ts
  src/engine/               pure compute, no DOM; runs in the worker and in node (vitest)
  src/data/                 gfn1-basis.json, gfn2-basis.json (H-Rn), tsparams.json; bundled as JSON modules
  src/vendor/tblite/        tblite 0.8 WebAssembly (ES6 emscripten module)
  src/vendor/rdkit/         custom RDKit MinimalLib build with ETKDG + MMFF/UFF + constraints
tests/engine/*.test.ts      vitest, node
tests/goldens/<area>/       fixtures from the Python reference
tests/e2e/                  playwright (node API, chromium), against `vite preview` on :8790
tools/goldens/*.py          golden generators (Python; run against the desktop code)
tools/wasm/                 tblite -> wasm build scripts (EC2)
tools/rdkit-wasm/           RDKit MinimalLib custom build (EC2)
.github/workflows/pages.yml build app -> site root, copy talk/ -> /talk/
```

Two worker instances of the same script: one serves the interactive endpoints (single point,
orbitals, IBOs, prep), one runs long jobs (Minimize, GFN TS), so a running TS search does not
freeze the orbital panel, as the threaded server did not.

## Endpoint surface kept (server.py -> engine/handlers.ts)

HTTP-style (`post`): /api/smiles, /api/load, /api/addh, /api/fragment, /api/singlepoint,
/api/orbital, /api/bond_orbitals, /api/donor_acceptor, /api/ibos, /api/untrack, /api/export
(xyz/mol/molden). Jobs: `ffmin` (Minimize), `gfnts` (GFN TS). Dropped: sella, scans, freq, irc,
xtb_opt, tsmin, guidedts, autots, relax, clean, assemble, pauling, ibo_flow, energy_rel.

## Modules, owners, dependencies

| id | module(s) | reference | goldens | depends on | owner | status |
|---|---|---|---|---|---|---|
| L0 | scaffold: package.json, tsconfig, vitest, engine/types.ts, elements.ts, shells.ts, data/*.json, tools/goldens/{cases,basis_json}.py | elements.py, basis.shells_for | cases.json | – | lead | done |
| W1 | engine/linalg.ts (symmetric eigensolver, S^±1/2), engine/marching.ts (marching cubes) | numpy.linalg.eigh, skimage.measure.marching_cubes | numeric/ | L0 | worker | done |
| W2 | RDKit MinimalLib custom wasm build (EC2) + engine/rdkit.ts bindings | RDKit 2026.09.3 | – | L0 | worker | done |
| W3 | Vite config, UI moved to app/ (JS first), api.ts seam to workers, base-aware URLs, Pages workflow | web/, server.py routes | – | L0 | worker | done |
| W4 | engine/tblite.ts (full single point), engine/optimizer.ts, engine/gfnts.ts | engines/tb.py, tsclean.relax, web/js/tbworker.js | tb/ | L0 | worker | done |
| W5 | engine/basis.ts (AO values, grids, fast MO grid, AO matrix), engine/molden.ts | basis.py | basis/ | L0 | worker | done |
| W6 | engine/overlap.ts (Obara–Saika, S and cross-geometry S, tblite AO order) | integrals.overlap/cross_overlap (pyscf) | overlap/ | L0 | worker | done |
| W7 | engine/ibo.ts (IBOs, labels, bond orbitals, antibonds, Fock, E(2), Lowdin) | integrals.py | ibo/ | W1 | worker | – |
| W8 | engine/molecule.ts, engine/prep.ts (smiles/load/addh/fragment), engine/ffmin.ts | molecule.py, embed._rdkit_graph, tsff.minimize, server fragment | prep/ | W2 | worker | done |
| W9 | engine/session.ts (live.py), engine/isosurface.ts, engine/handlers.ts, worker wiring | live.py, server.py | endpoints/ | W1 W4 W5 W6 W7 (W8) | worker | done |
| W10 | UI -> TypeScript | web/js | e2e | W3 W9 | worker | done |
| L1 | delete Python (server, pyproject, tests/*.py, benchmarks), README, e2e | – | – | all | lead | done |

## Golden tolerances

Energies 1e-8 Eh where deterministic; gradients 1e-7 Eh/bohr; geometries after the same optimiser
~1e-3 Å; overlaps 1e-10; eigenvalues 1e-10; orbital coefficients compared up to a per-column
sign (and up to rotation inside degenerate blocks); isosurface areas 0.5%, vertex counts 2%.

## Decisions

- **Linear algebra in pure TS** (Householder tridiagonalisation + implicit QL, the EISPACK
  tred2/tql2 pair), validated against numpy. Matrices are at most a few hundred square, where this
  is milliseconds, so the tblite wasm rebuild with exported LAPACK is not needed.
- **RDKit:** stock @rdkit/rdkit 2026.9.3 (same version as the Python reference) has no 3D
  embedding and no force fields (checked its .d.ts: only 2D coordgen). So a custom MinimalLib build
  on EC2 adds bindings for ETKDG, MMFF94/UFF with distance and angle constraints, AddHs with
  coordinates and DetermineBonds.
- **Golden generators stay Python** (tools/goldens) and import `labile` from a `desktop` checkout.
  They are the only Python on main after the merge; they are test tooling, not the app.
- Constants as elements.py defines them (bohr = 0.52917721092 Å).
- **Deliberate deviation, transition metals (W6):** the Python reference `integrals.tblite_to_pyscf_perm`
  assumes PySCF keeps tblite's shell order, but PySCF sorts shells by l, while tblite/xtb order the
  Sc–Cu, Y–Ag, La–Au shells d, s, p. So the desktop overlap (and Löwdin, IBOs, exact tracking) is
  scrambled for those 41 elements. Verified on TiCl3O2/GFN2: tblite's own C satisfies C^T S C = 1 to
  1.6e-10 only in the d,s,p order (error 2.08 in sorted order). The TS overlap uses the correct
  order; goldens for main-group elements still match `integrals.overlap` to 1e-13. The desktop
  branch should get the same fix if it keeps being used for metals.

## Log

- 2026-12-14 22:30 L0 scaffold committed; basis JSON for H–Rn (GFN1 and GFN2, 86 elements each;
  Mn, Mo, Tc, W, Re, Os, Ir needed a higher-spin atom for xtb to write Molden).
- 22:40 W1–W6 started in parallel (W2 builds RDKit wasm on EC2 m8azn, 5 h self-terminate cap).
- 22:45 W1 linalg + marching cubes (17 tests; skimage counts identical), W3 Vite shell + worker seam + Pages workflow, W5 basis/Molden (58), W6 overlaps (34, 5e-14 vs PySCF), W7 IBO/E(2) (65) merged.
- 22:55 W4 tblite/optimizer/GFN TS merged (45 tests; GFN TS identical step counts, coords 1e-13 Å vs Python). W9 integration started.
- 23:10 W9 session/isosurface/handlers merged (tracking through an avoided crossing matches Python frame by frame; e2e green for orbitals). W2 RDKit wasm merged (EC2 i-06e6a610b826730d5, ~25 min, terminated; bit-for-bit vs Python RDKit). W8 prep/Minimize and W10 UI->TS started.
- 23:40 W8 prep/Minimize (76 tests, Minimize within 4e-10 Å of tsff) and W10 UI->TS (strict, tsc clean) merged. L1: Python package, server, pytest suites, benchmarks/ and data/ removed (they stay on `desktop`); README rewritten; golden generators run against a desktop checkout via tools/goldens/run_all.sh.
- 23:45 Final: vitest 17 files / 362 tests green; tsc clean; production build + Pages layout (app at /labile/, talk at /labile/talk/) served by vite preview; e2e smoke (GFN TS, single point, HOMO isosurface, IBOs, bond orbitals, re-tracking after a drag) and an RDKit check (SMILES, Minimize, mol export) pass in headless chromium with no console errors.

## Open items for Samuel

- Pages: switch the repository's Pages source to "GitHub Actions" for .github/workflows/pages.yml to deploy (not done; no push).
- CLAUDE.md (gitignored, only in the main checkout) still describes the Python layout; update after merge.
- docs/SUBMISSION.md, GAP-EVIDENCE.md etc. link to benchmarks/ and data/, which now live only on `desktop`.
- Python left on main: tools/goldens (test tooling), tools/wasm/compare.py, talk/*.py (figure scripts). Remove if "no Python" should be literal.
- The desktop branch has the transition-metal overlap permutation bug (see Decisions).
- Payload: tblite.wasm 4.7 MB (1.6 MB gzip), RDKit wasm 8.4 MB (2.4 MB gzip; unused MinimalLib features could be trimmed). Only chromium (swiftshader) was tested; no Safari/Firefox run.
