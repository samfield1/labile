# Off-the-shelf methods vs DFT transition states (2026-12-12)

Test: Sella (Cartesian, FD Hessian) started AT the DFT TS with each method, gas phase; FD Hessian at the end. Cell = imaginary count, max |Δ| forming/breaking pair vs DFT (Å) / reaction-centre RMSD (Å). ✅ = 1 imaginary and every pair within 0.20 Å; 🟡 = 1 imaginary, pairs off by more; ❌ = lost the saddle. References: Boger TS* at M06-2X-D3/def2-TZVP/SMD(MeCN) (SI; solvated, so gas-phase methods are disadvantaged on the zwitterionic N2-loss steps); DA-* at B3LYP-D3(BJ)/def2-SVP gas (ORCA 6.1, this work). Run on garibaldi, jobs in ~/claude-jobs/tsbench.

| TS | step | GFN2-xTB | GFN1-xTB | GFN-FF | AIMNet2 | MACE-OFF23-M | ANI-2x |
|---|---|---|---|---|---|---|---|
| DA-butadiene-ethylene | Diels-Alder (sync) | ✅ 1i Δ0.04 / 0.04 | ✅ 1i Δ0.01 / 0.03 | ❌ 0i Δ3.07 / 1.32 | ✅ 1i Δ0.07 / 0.04 | 🟡 1i Δ5.72 / 2.55 | ❌ 2i Δ1.17 / 0.41 |
| DA-cp-acrolein-endo | Diels-Alder (async) | ✅ 1i Δ0.17 / 0.08 | ✅ 1i Δ0.12 / 0.07 | ❌ 0i Δ5.96 / 2.70 | ✅ 1i Δ0.04 / 0.06 | 🟡 1i Δ1.19 / 0.44 | 🟡 1i Δ1.07 / 0.39 |
| TS-S1 | N2 loss (open) | ❌ 0i Δ11.68 / 4.77 | 🟡 1i Δ0.39 / 0.16 | 🟡 1i Δ1.63 / 0.61 | 🟡 1i Δ0.24 / 0.11 | — | 🟡 1i Δ0.40 / 0.14 |
| TS-S10 | ring closure | 🟡 1i Δ0.26 / 0.11 | ❌ 0i Δ2.99 / 1.48 | ❌ 0i Δ1.91 / 0.67 | 🟡 1i Δ1.66 / 0.61 | — | ✅ 1i Δ0.01 / 0.09 |
| TS-S2 | N2 loss (open) | ❌ 0i Δ0.90 / 0.29 | ✅ 1i Δ0.19 / 0.10 | ❌ 0i Δ0.35 / 0.14 | 🟡 1i Δ0.31 / 0.21 | — | 🟡 1i Δ0.30 / 0.14 |
| TS-S3 | N2 loss (open) | ❌ 0i Δ5.57 / 2.43 | ✅ 1i Δ0.17 / 0.08 | ❌ 0i Δ0.36 / 0.15 | 🟡 1i Δ0.32 / 0.15 | — | ❌ 2i Δ0.32 / 0.15 |
| TS-S4 | N2 loss (open) | ❌ 0i Δ11.61 / 4.53 | 🟡 1i Δ0.55 / 0.20 | ❌ 0i Δ2.38 / 1.10 | ❌ 0i Δ0.30 / 0.18 | — | ❌ 0i Δ0.60 / 0.20 |
| TS-S5 | N2 loss (open) | 🟡 1i Δ0.58 / 0.22 | 🟡 1i Δ0.25 / 0.11 | ❌ 0i Δ0.43 / 0.17 | 🟡 1i Δ0.30 / 0.12 | — | 🟡 1i Δ0.40 / 0.15 |
| TS-S6 | N2 loss (open) | ❌ 0i Δ1.72 / 0.64 | ✅ 1i Δ0.18 / 0.07 | ❌ 0i Δ0.35 / 0.42 | 🟡 1i Δ0.28 / 0.12 | — | 🟡 1i Δ0.27 / 0.11 |
| TS-S7 | N-attack | ✅ 1i Δ0.05 / 0.07 | ✅ 1i Δ0.10 / 0.14 | ❌ 0i Δ1.31 / 0.60 | ✅ 1i Δ0.08 / 0.09 | — | ✅ 1i Δ0.04 / 0.16 |
| TS-S8 | ring closure | ❌ 0i Δ0.49 / 0.16 | 🟡 1i Δ0.85 / 0.27 | ❌ 0i Δ1.96 / 0.71 | 🟡 1i Δ1.03 / 0.37 | — | ✅ 1i Δ0.01 / 0.10 |
| TS-S9 | N-attack | ❌ 0i Δ2.66 / 1.22 | ✅ 1i Δ0.13 / 0.07 | ❌ 0i Δ0.99 / 0.36 | ✅ 1i Δ0.08 / 0.06 | — | ✅ 1i Δ0.09 / 0.05 |
| TS1 | N-attack | ✅ 1i Δ0.07 / 0.09 | 🟡 1i Δ0.29 / 0.15 | ❌ 0i Δ1.62 / 0.58 | ❌ 2i Δ0.46 / 0.39 | — | ✅ 1i Δ0.12 / 0.12 |
| TS10 | N-attack | ❌ 0i Δ13.46 / 6.32 | ✅ 1i Δ0.12 / 0.10 | 🟡 1i Δ1.00 / 0.48 | ✅ 1i Δ0.19 / 0.08 | — | ✅ 1i Δ0.11 / 0.21 |
| TS11 | ring closure | ✅ 1i Δ0.12 / 0.08 | ❌ 0i Δ2.12 / 0.88 | ❌ 0i Δ2.10 / 0.88 | 🟡 1i Δ1.72 / 0.62 | — | ✅ 1i Δ0.06 / 0.09 |
| TS12 | retro-DA N2 loss | ❌ 0i Δ0.05 / 0.10 | ❌ 0i Δ0.08 / 0.12 | ❌ 0i Δ0.09 / 0.09 | 🟡 1i Δ1.97 / 0.71 | — | ❌ 0i Δ0.01 / 0.07 |
| TS13 | N2 loss (open) | ❌ 0i Δ7.15 / 3.01 | ✅ 1i Δ0.20 / 0.08 | ❌ 0i Δ0.35 / 0.25 | 🟡 1i Δ0.30 / 0.13 | — | 🟡 1i Δ0.26 / 0.09 |
| TS14 | proton transfer | ✅ 1i Δ0.13 / 0.22 | ✅ 1i Δ0.04 / 0.35 | 🟡 1i Δ0.50 / 0.42 | ✅ 1i Δ0.02 / 0.20 | — | ✅ 1i Δ0.12 / 0.11 |
| TS15 | 6pi electrocyclization | ❌ 0i Δ0.76 / 0.36 | ❌ 0i Δ0.57 / 0.23 | ❌ 3i Δ1.30 / 0.73 | ❌ 0i Δ0.83 / 0.33 | — | ✅ 1i Δ0.14 / 0.13 |
| TS16 | 6pi electrocyclization | ✅ 1i Δ0.10 / 0.16 | ✅ 1i Δ0.18 / 0.14 | 🟡 1i Δ0.31 / 0.22 | ✅ 1i Δ0.08 / 0.05 | — | ✅ 1i Δ0.04 / 0.14 |
| TS2 | ring closure | ❌ 0i Δ1.61 / 0.56 | 🟡 1i Δ0.53 / 0.18 | ❌ 0i Δ2.13 / 0.82 | 🟡 1i Δ0.57 / 0.25 | — | ✅ 1i Δ0.01 / 0.14 |
| TS3 | retro-DA N2 loss | 🟡 1i Δ0.29 / 0.10 | 🟡 1i Δ0.21 / 0.07 | ❌ 0i Δ0.30 / 0.10 | ❌ 2i Δ0.14 / 0.18 | — | ❌ 2i Δ0.17 / 0.07 |
| TS4 | N2 loss (open) | 🟡 1i Δ0.70 / 0.22 | ✅ 1i Δ0.18 / 0.08 | 🟡 1i Δ0.36 / 0.22 | 🟡 1i Δ0.31 / 0.11 | — | 🟡 1i Δ0.31 / 0.13 |
| TS5 | proton transfer | ✅ 1i Δ0.11 / 0.23 | ✅ 1i Δ0.13 / 0.23 | ❌ 0i Δ0.47 / 0.14 | ✅ 1i Δ0.19 / 0.14 | — | ✅ 1i Δ0.13 / 0.08 |
| TS6 | 6pi electrocyclization | 🟡 1i Δ0.25 / 0.09 | ✅ 1i Δ0.05 / 0.14 | ❌ 0i Δ0.89 / 0.47 | ✅ 1i Δ0.00 / 0.06 | — | ❌ 0i Δ0.50 / 0.20 |
| TS7 |  | ✅ 1i Δ0.11 / 0.26 | ✅ 1i Δ0.13 / 0.29 | 🟡 1i Δ0.96 / 0.27 | ✅ 1i Δ0.04 / 0.15 | — | ✅ 1i Δ0.12 / 0.16 |
| TS8 |  | ❌ 0i Δ0.49 / 0.21 | ✅ 1i Δ0.16 / 0.07 | 🟡 1i Δ1.07 / 0.49 | ✅ 1i Δ0.05 / 0.06 | — | ❌ 2i Δ0.21 / 0.12 |
| TS9 |  | ❌ 0i Δ2.54 / 1.43 | ✅ 1i Δ0.18 / 0.08 | ❌ 0i Δ0.72 / 0.36 | ✅ 1i Δ0.13 / 0.26 | — | ❌ 0i Δ0.47 / 0.17 |

| method | kept (1 imag, pairs ≤0.20 Å) | 1 imag at all | median max Δpair Å | median core RMSD Å | median s |
|---|---|---|---|---|---|
| GFN2-xTB | 9/28 | 14/28 | 0.49 | 0.22 | 57 |
| GFN1-xTB | 17/28 | 24/28 | 0.18 | 0.13 | 61 |
| GFN-FF | 0/28 | 7/28 | 0.97 | 0.45 | 48 |
| AIMNet2 | 12/28 | 24/28 | 0.26 | 0.15 | 65 |
| MACE-OFF23-M | 0/2 | 2/2 | 3.46 | 1.49 | 374 |
| ANI-2x | 13/28 | 20/28 | 0.16 | 0.13 | 61 |
