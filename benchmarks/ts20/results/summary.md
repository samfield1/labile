### Measurement 1: structure fidelity (lobile TS structure vs DFT TS)

Pass = core RMSD <= 0.25 A and every forming/breaking bond within 0.15 A. Medians over TSs with at least one drawn half bond. Time is the button only (embedding + minimize), one core.

| engine | split | n | core RMSD | heavy RMSD | max abs d err | core<=0.25 | bonds<=0.15 | pass | right face | time s |
|---|---|---|---|---|---|---|---|---|---|---|
| CEILING: M0c relax from DFT TS | train | 57/57 | 0.08 | 0.12 | 0.16 | 98% | 49% | 49% | 100% | 1.68 |
| CEILING: M0c relax from DFT TS | test | 28/30 | 0.10 | 0.53 | 0.22 | 68% | 32% | 32% | 100% | 10.41 |
| CEILING: M0c relax from DFT TS | all | 85/87 | 0.08 | 0.13 | 0.19 | 88% | 44% | 44% | 100% | 2.58 |
| CEILING: GFN2 restrained relax from DFT TS | train | 57/57 | 0.07 | 0.12 | 0.15 | 98% | 51% | 51% | 100% | 1.12 |
| CEILING: GFN2 restrained relax from DFT TS | test | 28/30 | 0.08 | 0.11 | 0.21 | 68% | 32% | 32% | 100% | 5.04 |
| CEILING: GFN2 restrained relax from DFT TS | all | 85/87 | 0.07 | 0.12 | 0.19 | 88% | 45% | 45% | 100% | 2.09 |
| M0 quick_clean (as shipped) | train | 57/57 | 0.36 | 1.62 | 0.27 | 37% | 21% | 14% | 93% | 8.31 |
| M0 quick_clean (as shipped) | test | 28/30 | 0.64 | 2.75 | 0.45 | 7% | 4% | 0% | 100% | 27.48 |
| M0 quick_clean (as shipped) | all | 85/87 | 0.52 | 1.90 | 0.34 | 27% | 15% | 9% | 95% | 13.47 |
| M1 guided front half | train | 57/57 | 0.32 | 1.54 | 0.26 | 44% | 21% | 16% | 96% | 18.19 |
| M1 guided front half | test | 28/30 | 0.58 | 2.59 | 0.45 | 14% | 0% | 0% | 100% | 69.59 |
| M1 guided front half | all | 85/87 | 0.48 | 1.90 | 0.38 | 34% | 14% | 11% | 98% | 32.92 |
| M0c calibrated quick_clean | train | 57/57 | 0.29 | 1.59 | 0.17 | 49% | 49% | 26% | 95% | 9.26 |
| M0c calibrated quick_clean | test | 28/30 | 0.68 | 2.64 | 0.22 | 11% | 29% | 7% | 93% | 26.42 |
| M0c calibrated quick_clean | all | 85/87 | 0.46 | 1.83 | 0.20 | 36% | 42% | 20% | 94% | 18.47 |
| M2 partial-bond FF (no QM) | train | 57/57 | 0.38 | 1.74 | 0.20 | 32% | 40% | 19% | 96% | 0.19 |
| M2 partial-bond FF (no QM) | test | 28/30 | 0.64 | 2.64 | 0.27 | 11% | 29% | 7% | 89% | 0.61 |
| M2 partial-bond FF (no QM) | all | 85/87 | 0.48 | 1.99 | 0.23 | 25% | 36% | 15% | 94% | 0.35 |
| M3 FF + GFN1 polish | train | 57/57 | 0.28 | 1.70 | 0.17 | 44% | 47% | 25% | 95% | 2.10 |
| M3 FF + GFN1 polish | test | 28/30 | 0.65 | 2.53 | 0.22 | 14% | 32% | 11% | 86% | 7.53 |
| M3 FF + GFN1 polish | all | 85/87 | 0.46 | 1.93 | 0.19 | 34% | 42% | 20% | 92% | 4.34 |
| M2e FF ensemble, GFN1-ranked | train | 57/57 | 0.40 | 1.61 | 0.20 | 39% | 39% | 21% | 98% | 1.27 |
| M2e FF ensemble, GFN1-ranked | test | 28/30 | 0.59 | 2.57 | 0.28 | 14% | 29% | 4% | 100% | 3.68 |
| M2e FF ensemble, GFN1-ranked | all | 85/87 | 0.46 | 1.95 | 0.24 | 31% | 35% | 15% | 99% | 2.22 |
| M4 FF ensemble + GFN1 polish | train | 57/57 | 0.26 | 1.64 | 0.17 | 47% | 47% | 26% | 98% | 8.14 |
| M4 FF ensemble + GFN1 polish | test | 28/30 | 0.58 | 2.51 | 0.22 | 14% | 32% | 4% | 100% | 24.01 |
| M4 FF ensemble + GFN1 polish | all | 85/87 | 0.46 | 1.84 | 0.19 | 36% | 42% | 19% | 99% | 14.62 |
| M5 M4 + CREST (GFN-FF, constrained) | train | 56/57 | 0.20 | 1.55 | 0.17 | 57% | 46% | 27% | 100% | 49.92 |
| M5 M4 + CREST (GFN-FF, constrained) | test | 28/30 | 0.54 | 2.34 | 0.22 | 14% | 32% | 7% | 100% | 270.70 |
| M5 M4 + CREST (GFN-FF, constrained) | all | 84/87 | 0.38 | 1.87 | 0.19 | 43% | 42% | 20% | 100% | 75.59 |
| M6 M5 ranked + relaxed at GFN2 | train | 56/57 | 0.20 | 1.45 | 0.17 | 59% | 46% | 29% | 100% | 48.98 |
| M6 M5 ranked + relaxed at GFN2 | test | 28/30 | 0.52 | 2.48 | 0.22 | 21% | 32% | 7% | 100% | 321.25 |
| M6 M5 ranked + relaxed at GFN2 | all | 84/87 | 0.37 | 1.79 | 0.19 | 46% | 42% | 21% | 100% | 71.38 |
| SEAM, MMFF diabats (prior art) | train | 38/57 | 0.27 | 1.44 | 0.16 | 47% | 45% | 18% | 95% | 1.88 |
| SEAM, MMFF diabats (prior art) | test | 9/30 | 0.64 | 2.57 | 0.13 | 11% | 56% | 0% | 100% | 4.75 |
| SEAM, MMFF diabats (prior art) | all | 47/87 | 0.32 | 1.77 | 0.16 | 40% | 47% | 15% | 96% | 2.12 |

### Measurement 2: instant energy vs selectivity

dE = E(minor) - E(major), GFN1-xTB electronic energy, gas phase, kcal/mol, lowest structure per side. Positive = major favoured (right sign). ddG is the paper's DFT Gibbs difference in its solvent model: not the same quantity.

| paper | step | split | DFT ddG | expt | dft | oracle | oracle2 | M0 | M1 | M0c | M2 | M3 | M2e | M4 | M5 | M6 | SEAM |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 01-glauconic | 9-ring enolate C-alkylation | train | 2.3 | epimer not observed | +7.6 | +0.9 | +0.0 | +20.4 | -1.7 | +1.7 | -4.9 | +1.6 | -2.8 | +6.5 | +1.8 | -6.3 |  |
| 02-daphnepapytone | NaBH4 axial vs equatorial | test | 1.55 | epimer not observed | -0.8 | -1.4 | +4.6 | -38.9 | -1.0 | -38.9 | +31.9 | -50.8 | +0.5 | -5.3 | -15.2 | -11.6 |  |
| 03-palhinine | L-Selectride reduction | train | 13.2 | major only | +17.3 | +16.0 | +16.5 | +2.1 | -11.2 | +2.6 | +19.1 | +22.3 | +14.8 | +2.3 | -11.4 | -11.0 |  |
| 04-leptosphin | HPESW aldol | test | 6.36 | 19:1 | +2.4 | +4.1 | +3.9 | -0.2 | +1.0 | -37.5 | -165.7 | +56.7 | +2132.6 | +0.7 | -5.1 | +2.7 |  |
| 05-aogacillin | dioxolanone aldol (19a) | train | None | 19a favoured | +6.2 | +13.6 | +15.6 | +1.5 | +4.8 | -3.0 | +4.8 | +2.8 | -9.2 | -5.9 | -5.9 | -5.9 |  |
| 05-aogacillin | dioxolanone aldol (19b) | train | None | 19b favoured | -2.8 | -1.9 | -1.1 | +2.5 | +0.5 | +1.5 | +4.2 | +8.9 | -7.2 | -4.8 | -4.8 | -4.8 |  |
| 06-cyclolignans | radical cyclization 7a | test | 0.6 | 2.6:1 | +0.5 | +0.1 | -1.3 | -119.6 | +0.9 | +7.3 | -3.2 | -3.6 | +0.2 | +1.7 | -0.1 | -0.3 |  |
| 06-cyclolignans | radical cyclization 7q (tBu) | test | 1.4 | >20:1 | +0.5 | +0.0 | +0.2 | +2.9 | +3.0 | +2.7 | +0.9 | +0.8 | +0.1 | +0.1 | -0.2 | -0.3 |  |
| 07-pgd2 | 5-exo radical cyclization (5a) | train | 1.5 | >=20:1 | +3.0 | +2.9 | +2.8 | +4.2 | -1.1 | -3.8 | +5.7 | +6.0 | +2.5 | +3.4 | -1.3 | -2.3 |  |
| 07-pgd2 | 5-exo radical cyclization (5l, reversed) | train | 1.5 | reversed selectivity | -2.3 | -3.2 | -2.1 | +5.3 | +5.1 | +8.9 | +8.0 | +9.7 | +5.5 | +4.7 | +2.6 | +2.9 |  |
| 08-pseudolaric | (4+3) exo vs endo (11') | test | 1.9 | >100:1 (matches dr) | +9.9 | -0.1 | -0.9 | -10.7 | +12.7 | +0.0 | +0.0 | +0.0 | +11.6 | +18.2 | +12.3 | +8.8 |  |
| 08-pseudolaric | (4+3) exo vs endo (21') | test | 1.1 | n/a | -3.3 | -0.1 | -0.9 | -41.5 | -2.4 | +56.5 | -303.6 | -12.7 | +6.8 | -0.2 | +1.5 | -3.6 |  |

| engine | split | pairs | sign right | MAE vs DFT ddG | Spearman |
|---|---|---|---|---|---|
| dft | train | 6 | 4/6 | 3.7 | 1.00 |
| dft | test | 6 | 4/6 | 3.3 | 0.66 |
| dft | all | 12 | 8/12 | 3.4 | 0.73 |
| oracle | train | 6 | 4/6 | 2.6 | 0.80 |
| oracle | test | 6 | 3/6 | 1.7 | -0.03 |
| oracle | all | 12 | 7/12 | 2.1 | 0.55 |
| oracle2 | train | 6 | 4/6 | 2.6 | 0.80 |
| oracle2 | test | 6 | 3/6 | 2.2 | 0.71 |
| oracle2 | all | 12 | 7/12 | 2.4 | 0.68 |
| M0 | train | 6 | 6/6 | 8.9 | -0.40 |
| M0 | test | 6 | 1/6 | 37.3 | 0.66 |
| M0 | all | 12 | 7/12 | 26.0 | 0.37 |
| M1 | train | 6 | 3/6 | 8.6 | -1.00 |
| M1 | test | 6 | 4/6 | 4.0 | 0.49 |
| M1 | all | 12 | 7/12 | 5.9 | -0.19 |
| M0c | train | 6 | 4/6 | 6.0 | -0.20 |
| M0c | test | 6 | 3/6 | 24.9 | -0.77 |
| M0c | all | 12 | 7/12 | 17.3 | -0.61 |
| M2 | train | 6 | 5/6 | 5.9 | 0.20 |
| M2 | test | 6 | 2/6 | 85.5 | 0.14 |
| M2 | all | 12 | 7/12 | 53.7 | 0.19 |
| M3 | train | 6 | 6/6 | 5.6 | 0.20 |
| M3 | test | 6 | 2/6 | 20.5 | 0.49 |
| M3 | all | 12 | 8/12 | 14.6 | 0.59 |
| M2e | train | 6 | 3/6 | 2.9 | 0.20 |
| M2e | test | 6 | 6/6 | 357.4 | 0.71 |
| M2e | all | 12 | 9/12 | 215.6 | 0.45 |
| M4 | train | 6 | 4/6 | 5.0 | -0.40 |
| M4 | test | 6 | 4/6 | 5.4 | 0.14 |
| M4 | all | 12 | 8/12 | 5.3 | 0.32 |
| M5 | train | 6 | 2/6 | 7.3 | -0.80 |
| M5 | test | 6 | 2/6 | 6.9 | -0.26 |
| M5 | all | 12 | 4/12 | 7.0 | -0.30 |
| M6 | train | 6 | 1/6 | 9.5 | -1.00 |
| M6 | test | 6 | 2/6 | 5.2 | 0.43 |
| M6 | all | 12 | 3/12 | 6.9 | -0.20 |
| dft/GFN2 | train | 6 | 4/6 | 1.6 | 1.00 |
| dft/GFN2 | test | 6 | 4/6 | 2.2 | 0.66 |
| dft/GFN2 | all | 12 | 8/12 | 2.0 | 0.73 |
| oracle/GFN2 | train | 6 | 4/6 | 2.0 | 0.80 |
| oracle/GFN2 | test | 6 | 6/6 | 0.9 | 0.43 |
| oracle/GFN2 | all | 12 | 10/12 | 1.3 | 0.39 |
| oracle2/GFN2 | train | 6 | 4/6 | 2.1 | 1.00 |
| oracle2/GFN2 | test | 6 | 4/6 | 1.4 | 0.43 |
| oracle2/GFN2 | all | 12 | 8/12 | 1.7 | 0.66 |
| M0/GFN2 | train | 6 | 5/6 | 12.9 | -0.40 |
| M0/GFN2 | test | 6 | 1/6 | 37.5 | 0.66 |
| M0/GFN2 | all | 12 | 6/12 | 27.7 | 0.37 |
| M1/GFN2 | train | 6 | 3/6 | 14.0 | -0.40 |
| M1/GFN2 | test | 6 | 5/6 | 6.1 | 0.09 |
| M1/GFN2 | all | 12 | 8/12 | 9.2 | -0.01 |
| M0c/GFN2 | train | 6 | 3/6 | 6.9 | -0.20 |
| M0c/GFN2 | test | 6 | 3/6 | 24.0 | -0.89 |
| M0c/GFN2 | all | 12 | 6/12 | 17.2 | -0.58 |
| M2/GFN2 | train | 5 | 4/5 | 5.6 | nan |
| M2/GFN2 | test | 6 | 1/6 | 83.0 | 0.26 |
| M2/GFN2 | all | 11 | 5/11 | 57.2 | 0.03 |
| M3/GFN2 | train | 6 | 5/6 | 6.1 | 0.20 |
| M3/GFN2 | test | 6 | 1/6 | 22.9 | 0.60 |
| M3/GFN2 | all | 12 | 6/12 | 16.2 | 0.64 |
| M2e/GFN2 | train | 5 | 3/5 | 1.5 | nan |
| M2e/GFN2 | test | 6 | 3/6 | 344.7 | 0.49 |
| M2e/GFN2 | all | 11 | 6/11 | 230.3 | 0.45 |
| M4/GFN2 | train | 6 | 5/6 | 3.9 | -0.20 |
| M4/GFN2 | test | 6 | 4/6 | 6.3 | 0.09 |
| M4/GFN2 | all | 12 | 9/12 | 5.3 | 0.35 |
| M5/GFN2 | train | 6 | 3/6 | 7.2 | -0.80 |
| M5/GFN2 | test | 6 | 3/6 | 6.3 | -0.43 |
| M5/GFN2 | all | 12 | 6/12 | 6.6 | -0.45 |
| M6/GFN2 | train | 6 | 3/6 | 6.6 | -0.80 |
| M6/GFN2 | test | 6 | 3/6 | 3.8 | 0.43 |
| M6/GFN2 | all | 12 | 6/12 | 4.9 | -0.04 |
