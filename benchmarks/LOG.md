# lobile benchmark log: Boger/Houk formal-IEDDA TSs

Each iteration appends a section. Newest at the bottom. See benchmarks/boger.py for the protocol.

## Iteration 1 — 2026-12-12 01:47 — baseline: Pauling c=0.3, partial order 0.5, auto_ts as shipped

Params: `{"order": 0.5, "c": null, "ceiling": true, "seed": 7}`. Level for all lobile numbers: GFN2-xTB/ALPB(acetonitrile). Reference: M06-2X-D3/def2-TZVP/SMD(MeCN).

| TS | step | partial pairs (DFT Å) | cold: nimag | cold RMSD→DFT | cold RMSD→GFN2 TS | pair MAE vs DFT | ceiling nimag / RMSD→DFT | ΔE‡ DFT | ΔE‡ GFN2 cold | s | ok |
|---|---|---|---|---|---|---|---|---|---|---|---|
| TS1 | N-attack | C4-N8 1.96 | 1 | 2.23 | 3.00 | 0.47 | 0 / 1.17 | 7.3 | 14.7 | 266 | ❌ |
| TS2 | ring closure | C1-N7 1.87 | 0 | 0.98 | 1.03 | 0.33 | 1 / 0.15 | 20.8 | -7.9 | 176 | ❌ |
| TS3 | retro-DA N2 loss | N3-C4 1.64; N5-N7 1.67 | 1 | 2.25 | 2.12 | 0.15 | 1 / 0.30 | 18.5 | 33.3 | 217 | ❌ |
| TS4 | N2 loss (open) | C17-N20 1.77; N18-N19 1.70 | 0 | 1.75 | 1.79 | 0.54 | 1 / 0.37 | 6.1 | -0.8 | 221 | ❌ |
| TS5 | proton transfer | N2-H3 1.20; H3-N9 1.37 | 1 | 1.49 | 1.45 | 0.65 | 1 / 0.35 | -39.4 | 28.7 | 181 | ❌ |
| TS6 | 6pi electrocyclization | C1-N18 2.10 | 0 | 0.50 | 0.63 | 0.61 | 1 / 0.29 | -39.1 | -1.1 | 147 | ❌ |
| TS-S1 | N2 loss (open) | C18-N21 1.94; N19-N20 1.77 | 0 | 2.62 | 3.01 | 0.20 | 1 / 0.70 | 23.4 | 69.1 | 300 | ❌ |
| TS-S2 | N2 loss (open) | C17-N20 1.75; N18-N19 1.70 | 0 | 1.78 | 1.74 | 0.23 | 1 / 0.28 | 12.6 | 105.9 | 313 | ❌ |
| TS-S3 | N2 loss (open) | C17-N20 1.77; N18-N19 1.71 | 1 | 2.67 | 2.96 | 0.30 | 0 / 0.44 | 9.8 | 64.3 | 244 | ❌ |
| TS10 | N-attack | C4-N11 2.01 | 0 | 1.89 | 2.79 | 0.53 | 0 / 2.52 | 2.5 | -35.6 | 56 | ❌ |
| TS11 | ring closure | C1-N9 1.84 | 1 | 1.79 | 1.80 | 0.37 | 1 / 0.08 | 18.2 | 8.9 | 92 | ❌ |
| TS12 | retro-DA N2 loss | C1-N9 1.59 | 1 | 1.65 | 1.71 | 0.11 | 0 / 0.60 | 15.8 | 8.9 | 95 | ❌ |
| TS13 | N2 loss (open) | C16-N20 1.67; N18-N19 1.70 | 0 | 1.95 | 2.00 | 0.17 | 1 / 0.40 | -4.3 | 70.0 | 109 | ❌ |
| TS14 | proton transfer | N2-H3 1.19; H3-N8 1.38 | 1 | 1.71 | 1.78 | 1.89 | 1 / 0.29 | -47.0 | 19.4 | 65 | ❌ |
| TS15 | 6pi electrocyclization | C1-N19 2.07 | 0 | 0.60 | 1.65 | 0.55 | 0 / 1.17 | -49.0 | -11.3 | 45 | ❌ |
| TS16 | 6pi electrocyclization | C1-N5 2.40 | 1 | 1.07 | 1.37 | 0.06 | 1 / 1.00 | -42.5 | 6.8 | 48 | ❌ |
| TS-S4 | N2 loss (open) | C18-N22 1.90; N20-N21 1.85 | 1 | 1.99 | 2.09 | 0.28 | 0 / 0.45 | 15.5 | 93.9 | 108 | ❌ |
| TS-S5 | N2 loss (open) | C17-N21 1.69; N19-N20 1.79 | 0 | 1.19 | 1.35 | 0.30 | 1 / 0.50 | -0.2 | 22.2 | 76 | ❌ |
| TS-S6 | N2 loss (open) | C16-N20 1.69; N18-N19 1.70 | 1 | 1.23 | 2.05 | 0.23 | 0 / 1.46 | -2.1 | 71.7 | 89 | ❌ |
| TS-S7 | N-attack | C4-N10 1.90 | 3 | 2.10 | 2.12 | 2.85 | 0 / 0.47 | — | — | 102 | ❌ |
| TS-S8 | ring closure | C1-N8 1.89 | 2 | 2.48 | 2.52 | 2.09 | 1 / 0.12 | — | — | 89 | ❌ |
| TS-S9 | N-attack | C4-N10 2.00 | 0 | 1.68 | 2.25 | 0.51 | 0 / 1.18 | — | — | 54 | ❌ |
| TS-S10 | ring closure | C1-N8 1.89 | 1 | 2.11 | 2.15 | 0.62 | 1 / 0.10 | — | — | 67 | ❌ |

**Success 0/23** (cold start reaches GFN2's own TS: 1 imaginary mode, every partial pair within 0.25 Å and heavy-atom RMSD < 0.5 Å of the Sella-from-DFT GFN2 TS).
Median cold RMSD→DFT 1.78 Å; median ceiling RMSD→DFT 0.44 Å (the floor set by GFN2 itself). Barrier error GFN2−DFT (electronic, from separated reactants): mean +33.4, MAE 42.8 kcal/mol over 19.
Mean wall time per TS (cold start, 1 core): 137 s.

