## Iteration 3 — 2026-12-12 10:14 — iter2 pipeline + cold start and TS conformers hold the drawn E/Z and R/S (enforceChirality, AssignStereochemistryFrom3D)

Params: `{"order": 0.5, "c": null, "ceiling": true, "seed": 7, "pipeline": "guided", "fallback": true, "stereo": true}`. Level for all lobile numbers: GFN2-xTB/ALPB(acetonitrile). Reference: M06-2X-D3/def2-TZVP/SMD(MeCN).

| TS | step | partial pairs (DFT Å) | lobile pairs (Å) | GFN2-TS pairs (Å) | nimag | core RMSD→DFT | core RMSD→GFN2 TS | heavy RMSD→DFT | ceiling nimag / core RMSD→DFT | ΔE DFT | ΔE GFN2 | s | result |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| TS1 | N-attack | C4-N8 1.96 | 1.58 | 4.14 | 0 | 1.43 | 1.72 | 2.93 | 0 / 0.98 | 7.3 | -3.4 | 274 | ⚪ no GFN2 TS |
| TS2 | ring closure | C1-N7 1.87 | 2.00 | 2.08 | 1 | 0.18 | 0.24 | 0.66 | 1 / 0.10 | 20.8 | -6.7 | 56 | ✅ |
| TS3 | retro-DA N2 loss | N3-C4 1.64; N5-N7 1.67 | 1.92 / 1.89 | 1.93 / 1.90 | 1 | 1.57 | 1.56 | 1.77 | 1 / 0.09 | 18.5 | 3.3 | 68 | ❌ |
| TS4 | N2 loss (open) | C17-N20 1.77; N18-N19 1.70 |  | 2.38 / 1.93 | ERR | — | — | — | 1 / 0.18 | 6.1 | — | 21 | ❌ |
| TS5 | proton transfer | N2-H3 1.20; H3-N9 1.37 | 1.26 / 1.27 | 1.27 / 1.26 | 1 | 0.22 | 0.03 | 0.42 | 1 / 0.23 | -39.4 | 16.2 | 64 | ✅ |
| TS6 | 6pi electrocyclization | C1-N18 2.10 | 2.36 | 2.37 | 1 | 0.26 | 0.25 | 0.67 | 1 / 0.09 | -39.1 | 14.2 | 56 | ✅ |
| TS-S1 | N2 loss (open) | C18-N21 1.94; N19-N20 1.77 | 2.29 / 1.50 | 3.25 / 3.16 | 1 | 1.27 | 1.52 | 2.39 | 1 / 0.63 | 23.4 | 49.7 | 306 | ⚪ no GFN2 TS |
| TS-S2 | N2 loss (open) | C17-N20 1.75; N18-N19 1.70 | 2.83 / 1.34 | 2.38 / 1.96 | 1 | 0.88 | 0.94 | 1.97 | 1 / 0.19 | 12.6 | 57.4 | 319 | ❌ |
| TS-S3 | N2 loss (open) | C17-N20 1.77; N18-N19 1.71 | 2.28 / 2.51 | 2.52 / 2.01 | 0 | 1.04 | 1.02 | 3.14 | 0 / 0.24 | 9.8 | 20.2 | 272 | ⚪ no GFN2 TS |
| TS10 | N-attack | C4-N11 2.01 | 2.80 | 10.93 | 1 | 0.82 | 3.67 | 2.07 | 0 / 3.97 | 2.5 | -8.7 | 24 | ⚪ no GFN2 TS |
| TS11 | ring closure | C1-N9 1.84 | 2.07 | 1.76 | 1 | 1.32 | 1.33 | 1.39 | 1 / 0.05 | 18.2 | 21.4 | 32 | ❌ |
| TS12 | retro-DA N2 loss | C1-N9 1.59 | 2.07 | 1.57 | 1 | 1.31 | 1.27 | 1.26 | 1 / 0.09 | 15.8 | 21.4 | 32 | ❌ |
| TS13 | N2 loss (open) | C16-N20 1.67; N18-N19 1.70 | 1.40 / 2.82 | 2.95 / 2.73 | 1 | 0.33 | 0.52 | 0.84 | 1 / 0.51 | -4.3 | 10.5 | 23 | ⚪ no GFN2 TS |
| TS14 | proton transfer | N2-H3 1.19; H3-N8 1.38 | 1.28 / 1.24 | 1.28 / 1.24 | 1 | 0.17 | 0.00 | 0.30 | 1 / 0.17 | -47.0 | 2.1 | 52 | ✅ |
| TS15 | 6pi electrocyclization | C1-N19 2.07 | 1.56 | 2.78 | 0 | 0.25 | 0.69 | 0.74 | 0 / 0.47 | -49.0 | 2.6 | 57 | ⚪ no GFN2 TS |
| TS16 | 6pi electrocyclization | C1-N5 2.40 | 2.33 | 2.33 | 1 | 0.17 | 0.01 | 1.12 | 1 / 0.17 | -42.5 | 11.4 | 20 | ✅ |
| TS-S4 | N2 loss (open) | C18-N22 1.90; N20-N21 1.85 | 2.25 / 4.61 | 2.94 / 3.74 | 1 | 1.27 | 1.20 | 1.76 | 0 / 0.65 | 15.5 | 63.0 | 88 | ⚪ no GFN2 TS |
| TS-S5 | N2 loss (open) | C17-N21 1.69; N19-N20 1.79 | 2.01 / 2.38 | 3.10 / 2.18 | 1 | 0.61 | 0.74 | 1.83 | 1 / 0.43 | -0.2 | -12.5 | 23 | ⚪ no GFN2 TS |
| TS-S6 | N2 loss (open) | C16-N20 1.69; N18-N19 1.70 | 1.46 / 2.30 | 2.76 / 2.18 | 0 | 1.20 | 1.33 | 1.88 | 0 / 0.39 | -2.1 | 24.4 | 83 | ⚪ no GFN2 TS |
| TS-S7 | N-attack | C4-N10 1.90 | 2.80 | 2.48 | 0 | 0.69 | 0.70 | 1.64 | 0 / 0.25 | — | — | 137 | ⚪ no GFN2 TS |
| TS-S8 | ring closure | C1-N8 1.89 | 1.92 | 1.98 | 1 | 0.16 | 0.21 | 0.53 | 1 / 0.07 | — | — | 26 | ✅ |
| TS-S9 | N-attack | C4-N10 2.00 | 3.13 | 4.61 | 0 | 0.77 | 1.10 | 2.08 | 0 / 1.23 | — | — | 91 | ⚪ no GFN2 TS |
| TS-S10 | ring closure | C1-N8 1.89 | 2.07 | 1.90 | 1 | 1.35 | 1.37 | 1.34 | 1 / 0.06 | — | — | 96 | ❌ |

**Success 6/12** where GFN2 has the saddle (11 of 23 steps have no GFN2/ALPB saddle near the DFT TS: Sella from the DFT TS loses it; those are a method limit and are not counted). Success = 1 imaginary mode, every partial pair within 0.20 Å and reaction-centre RMSD < 0.30 Å of GFN2's own TS (Sella from DFT TS).
Median reaction-centre RMSD→DFT 0.79 Å (all 22).
Median cold RMSD→DFT 1.51 Å; median ceiling RMSD→DFT 0.44 Å (the floor set by GFN2 itself). Barrier error GFN2−DFT (electronic, from separated reactants): mean +20.3, MAE 28.9 kcal/mol over 18.
Mean wall time per TS (cold start, 1 core): 100 s.

Errors:
- TS4: TBLiteRuntimeError: SCF not converged in 250 cycles

