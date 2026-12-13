# Night log 2026-12-12 → 13

- 22:05 start; plan in docs/NIGHT-PLAN.md
- 22:18 Phase 1 done: 59 DFT TS references from 18 of 20 papers (blocks → refs.json, pairs.json, 12 competing pairs).
  - BUG FIXED (lobile): open-shell Wiberg orders from tblite were mis-reshaped ((2,n,n) buffer read as (n,n,2)); every radical WBO was garbage. Test added.
  - Extractor: page headers "N of M" / "7. DFT Calculation" split the spiroaspertrione TS across pages (gave a 38-H "molecule"); fixed.
  - Forming-bond rule: WBO>=0.08, 1.15<=d/rcov<=1.75, not 1,3 (unless a stretched 3-ring bond), H only if not bonded elsewhere, plus a backside-nucleophile rule for SN2/SN1-like breaking bonds (glauconic, pseudolaric).
  - Open: daphnepapytone "TS" xyz have the hydride already on C (1.11 Å); reacting bonds unclear → no fidelity pairs. Asynchronous DA (acaulone, lugdunomycin) only get the short bond.
- 22:50 Train/test split FIXED before any engine result: test papers = 04 leptosphin, 06 cyclolignans, 08 pseudolaric, 14 spiroaspertrione, 16 acaulone, 02 daphnepapytone; train = old 28 + 01, 03, 05, 07, 13, 15.
- 22:55 Phase 2: benchmarks/ts20/textbook.py (drawing with no coordinates: graph + float orders + RDKit stereo tags + face parity labels at half-bond centres; rotation-invariance test). embed.ts_conformers(stereo=labels).
  - Smoke finding: drawn 0.5 -> Pauling target 1.85 A (C-C), DFT forming C-C median 2.22 A; M0 comes out ~0.44 A short. Calibration is the main lever.
- 23:05 Garibaldi jobs dft/M0/M1 (48742524-6), then M0c/M2/M3 (48742530-2) on all 87 refs.
- 23:10 Phase 3: calibrate.py (half-bond length ratio per element pair, train papers only) -> tsff.TS_RATIO; src/lobile/tsff.py partial-bond FF v0 (MMFF94/UFF + half-bond + approach-angle terms).
- 23:30 sella_ts control: from exact DFT TS lobile holds 17/28 = raw Sella. No bug; 0.05 Å noise genuinely loses half the basins.
- 23:45 SPEED TEST (Samuel asked): EC2 m8azn.6xlarge vs garibaldi emb0709, same M0c job: 78 s vs 332 s; 4.3x per core, identical results. Compute moves to EC2 (i-0df224efbdcbaf3b9, self-terminates 08:50 PST).
