<p align="center"><picture><source media="(prefers-color-scheme: dark)" srcset="logo.png"><img src="logo-light.png" alt="labile logo: an energy barrier over the name, the transition state marked as the dot of the i" width="320"></picture></p>

# labile

*labile*: bonds that are neither there nor not there.

labile is a 3D molecular editor for drawing transition states. You draw the TS itself, the way it
appears in a mechanism scheme, with forming and breaking bonds as half bonds, and labile turns it
into a 3D structure, an xTB energy, frontier orbitals, and an input file for the DFT step.

Everything runs in the browser: GFN1/GFN2-xTB through tblite compiled to WebAssembly, RDKit
(ETKDG, MMFF94) compiled to WebAssembly, and orbitals and isosurfaces in TypeScript. Nothing is
sent to a server, so unpublished structures stay on your machine.

## Run it

Open https://samfield1.github.io/labile/, or locally:

```bash
npm ci
npm run dev        # http://localhost:8790/labile/
npm test           # vitest: every engine module against goldens from the Python reference
npm run build      # static site in dist/ (base path /labile/; LABILE_BASE=/ for a root host)
```

## What it does

1. **Draw** with the Build and Select tools, from SMILES, or open xyz/mol/CDXML. Half bonds are
   drawn dotted. Charge and multiplicity are always set explicitly, never guessed.
2. **Minimize** (key `M`): MMFF94 with every half bond held at a TS-like length. Geometry only,
   well under a second.
3. **GFN TS** (key `T`): GFN1-xTB relax with every half bond held at that length, then a GFN2-xTB
   single point for the energy.
4. **Orbitals**: frontier orbitals tracked by maximum overlap as you edit, intrinsic bond orbitals,
   bonding/antibonding pairs and a donor–acceptor E(2) estimate, all on the xTB wavefunction.
5. **Snapshots** compare structures within a session (ΔE, same method only).
6. **Save** writes ORCA or Gaussian inputs (and xyz) for the DFT step.

## Status and limits

- **GFN TS returns a restrained minimum, not a saddle point.** Half bonds are held at one median
  length per element pair taken from a small set of published DFT TSs (mostly Diels–Alder and
  aldol-type C–C bonds). That length is not validated across reaction types, and for forming C–C
  bonds it is typically off by about 0.2 Å. Treat the output as a starting structure for a DFT TS
  optimization, not as the TS.
- Whether a drawn TS can be taken reliably to the xTB saddle (and on to the DFT saddle) is the
  open question this project is now working on.
- Energies are electronic, single points, gas phase unless an ALPB solvent is chosen.
- Tested in Chromium only.

The Python prototype (server, command line, the hackathon benchmark and its data) is parked on
branch `desktop`, tag `desktop-2026-12-14`. It is the numerical reference for the browser engine.
The hackathon talk is at https://samfield1.github.io/labile/talk/.

## Design commitments

1. **Half bonds are first-class.** You draw the transition state, not a reactant and a product.
   One drawing carries the bonds that change, the stereochemistry, the attacked face and the
   conformer.
2. **Orbitals are tracked, not indexed.** "HOMO" is a position in a sorted list, and it changes
   hands at avoided crossings. labile follows orbitals by maximum overlap and pins their phase.
3. **Preparation is the product.** The quantum chemistry takes seconds. The time goes to drawing
   the molecule and getting the charge right.

## Repository map

| path | what |
|---|---|
| `app/src/engine/` | the compute engine (runs in Web Workers): tblite single points and GFN TS, restrained L-BFGS, Minimize, SMILES/file prep, AO basis and grids, Obara–Saika overlaps, IBOs and E(2), tracked orbital session, marching cubes |
| `app/src/ui/` | the editor (three.js) |
| `app/src/api.ts`, `app/src/worker/` | the seam between UI and engine: two module workers |
| `app/src/vendor/` | tblite 0.8 and RDKit 2026.09.3 WebAssembly builds |
| `app/src/data/` | GFN1/GFN2 basis sets for H–Rn, TS length table |
| `tests/` | vitest suites and golden fixtures; `tests/e2e/smoke.mjs` drives the built app in Chromium |
| `tools/goldens/` | golden generators (Python, run against the `desktop` branch) |
| `tools/wasm/`, `tools/rdkit-wasm/` | how the two WebAssembly modules are built |
| `docs/` | `TS-REWRITE.md` (the port and its deliberate deviations), `WASM.md` (the tblite build) |
| `talk/` | the hackathon talk, served at /labile/talk/ |

## License

Copyright (C) 2026 Samuel Mansfield. labile is free software under the GNU Affero General Public
License v3.0 or later; see [`LICENSE`](LICENSE). If you run a modified version as a network
service, the AGPL requires you to offer its users the source.
