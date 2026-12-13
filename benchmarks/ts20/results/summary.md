### Measurement 1: structure fidelity (lobile TS structure vs DFT TS)

Pass = core RMSD <= 0.25 A and every forming/breaking bond within 0.15 A. Medians over TSs with at least one drawn half bond. Time is the button only (embedding + minimize), one core.

| engine | split | n | core RMSD | heavy RMSD | max abs d err | core<=0.25 | bonds<=0.15 | pass | right face | time s |
|---|---|---|---|---|---|---|---|---|---|---|
| M0 quick_clean (as shipped) | train | 57/57 | 0.28 | 1.76 | 0.29 | 47% | 19% | 14% | 98% | 22.54 |
| M0 quick_clean (as shipped) | test | 26/30 | 0.57 | 2.64 | 0.41 | 27% | 0% | 0% | 100% | 80.86 |
| M0 quick_clean (as shipped) | all | 83/87 | 0.44 | 1.93 | 0.36 | 41% | 13% | 10% | 99% | 44.32 |
| M1 guided front half | train | 43/44 | 0.27 | 1.68 | 0.24 | 49% | 30% | 19% | 100% | 46.30 |
| M1 guided front half | test | 10/12 | 0.61 | 1.68 | 0.41 | 10% | 0% | 0% | 100% | 103.35 |
| M1 guided front half | all | 53/56 | 0.43 | 1.68 | 0.35 | 42% | 25% | 15% | 100% | 54.89 |
| M0c calibrated quick_clean | train | 55/57 | 0.27 | 1.72 | 0.16 | 47% | 49% | 27% | 98% | 21.96 |
| M0c calibrated quick_clean | test | 22/30 | 0.51 | 2.33 | 0.20 | 18% | 41% | 9% | 100% | 80.41 |
| M0c calibrated quick_clean | all | 77/87 | 0.42 | 1.83 | 0.17 | 39% | 47% | 22% | 99% | 34.92 |
| M2 partial-bond FF (no QM) | train | 57/57 | 0.43 | 1.72 | 0.20 | 33% | 39% | 19% | 98% | 0.88 |
| M2 partial-bond FF (no QM) | test | 28/30 | 0.58 | 2.60 | 0.27 | 11% | 29% | 4% | 96% | 1.43 |
| M2 partial-bond FF (no QM) | all | 85/87 | 0.48 | 1.98 | 0.23 | 26% | 35% | 14% | 98% | 1.17 |
| M3 FF + GFN1 polish | train | 57/57 | 0.37 | 1.76 | 0.16 | 42% | 47% | 25% | 98% | 9.30 |
| M3 FF + GFN1 polish | test | 28/30 | 0.55 | 2.52 | 0.22 | 18% | 32% | 7% | 100% | 33.67 |
| M3 FF + GFN1 polish | all | 85/87 | 0.46 | 1.96 | 0.18 | 34% | 42% | 19% | 99% | 13.05 |

### Measurement 2: instant energy vs selectivity

dE = E(minor) - E(major), GFN1-xTB electronic energy, gas phase, kcal/mol, lowest structure per side. Positive = major favoured (right sign). ddG is the paper's DFT Gibbs difference in its solvent model: not the same quantity.

| paper | step | split | DFT ddG | expt | dft | M0 | M1 | M0c | M2 | M3 |
|---|---|---|---|---|---|---|---|---|---|---|
| 01-glauconic | 9-ring enolate C-alkylation | train | 2.3 | epimer not observed | +7.6 | -16.0 | +25.9 | +14.4 | +9.9 | +6.8 |
| 02-daphnepapytone | NaBH4 axial vs equatorial | test | 1.55 | epimer not observed | -0.8 | +13.7 | +11.5 | +13.7 |  |  |
| 03-palhinine | L-Selectride reduction | train | 13.2 | major only | +17.3 | -27.3 | -7.2 | -40.8 | +13.8 | +9.5 |
| 04-leptosphin | HPESW aldol | test | 6.36 | 19:1 | +2.4 | +1.8 | -0.1 | -2.9 | +1410.0 | +49.4 |
| 05-aogacillin | dioxolanone aldol (19a) | train | None | 19a favoured | +6.2 | -15.4 | -13.6 |  | -22.6 | -19.7 |
| 05-aogacillin | dioxolanone aldol (19b) | train | None | 19b favoured | -2.8 | +15.8 |  |  | +69.7 | +82.4 |
| 06-cyclolignans | radical cyclization 7a | test | 0.6 | 2.6:1 | +0.5 | -2.5 | -2.0 | +2.0 | -3.6 | -3.2 |
| 06-cyclolignans | radical cyclization 7q (tBu) | test | 1.4 | >20:1 | +0.5 | +5.4 | +4.6 | +0.4 | +0.4 | +0.8 |
| 07-pgd2 | 5-exo radical cyclization (5a) | train | 1.5 | >=20:1 | +3.0 | -1.0 | +1.6 | +5.1 | +2.1 | +4.9 |
| 07-pgd2 | 5-exo radical cyclization (5l, reversed) | train | 1.5 | reversed selectivity | -2.3 | -1.4 | +6.1 | +3.3 | -1.3 | -0.1 |
| 08-pseudolaric | (4+3) exo vs endo (11') | test | 1.9 | >100:1 (matches dr) | +9.9 |  |  |  | -9.2 | +7.6 |
| 08-pseudolaric | (4+3) exo vs endo (21') | test | 1.1 | n/a | -3.3 | -45.4 |  | -50.5 | +2.7 | -13.1 |

| engine | split | pairs | sign right | MAE vs DFT ddG | Spearman |
|---|---|---|---|---|---|
| dft | train | 6 | 4/6 | 3.7 | 1.00 |
| dft | test | 6 | 4/6 | 3.3 | 0.66 |
| dft | all | 12 | 8/12 | 3.4 | 0.73 |
| M0 | train | 6 | 1/6 | 16.0 | -0.80 |
| M0 | test | 5 | 3/5 | 14.1 | 0.60 |
| M0 | all | 11 | 4/11 | 14.9 | 0.07 |
| M1 | train | 5 | 3/5 | 12.2 | -0.40 |
| M1 | test | 4 | 2/4 | 5.6 | 0.40 |
| M1 | all | 9 | 5/9 | 8.9 | -0.10 |
| M0c | train | 4 | 3/4 | 17.9 | -0.20 |
| M0c | test | 5 | 3/5 | 15.1 | 0.00 |
| M0c | all | 9 | 6/9 | 16.3 | 0.10 |
| M2 | train | 6 | 4/6 | 2.9 | 1.00 |
| M2 | test | 5 | 3/5 | 284.3 | 0.30 |
| M2 | all | 11 | 7/11 | 159.2 | 0.58 |
| M3 | train | 6 | 4/6 | 3.3 | 1.00 |
| M3 | test | 5 | 3/5 | 13.5 | 0.90 |
| M3 | all | 11 | 7/11 | 8.9 | 0.90 |
