# Night log 2026-12-12 → 13

- 22:05 start; plan in docs/NIGHT-PLAN.md
- 22:18 Phase 1 done: 59 DFT TS references from 18 of 20 papers (blocks → refs.json, pairs.json, 12 competing pairs).
  - BUG FIXED (lobile): open-shell Wiberg orders from tblite were mis-reshaped ((2,n,n) buffer read as (n,n,2)); every radical WBO was garbage. Test added.
  - Extractor: page headers "N of M" / "7. DFT Calculation" split the spiroaspertrione TS across pages (gave a 38-H "molecule"); fixed.
  - Forming-bond rule: WBO>=0.08, 1.15<=d/rcov<=1.75, not 1,3 (unless a stretched 3-ring bond), H only if not bonded elsewhere, plus a backside-nucleophile rule for SN2/SN1-like breaking bonds (glauconic, pseudolaric).
  - Open: daphnepapytone "TS" xyz have the hydride already on C (1.11 Å); reacting bonds unclear → no fidelity pairs. Asynchronous DA (acaulone, lugdunomycin) only get the short bond.
- 22:25 Train/test split FIXED before any engine result: test papers = 04 leptosphin, 06 cyclolignans, 08 pseudolaric, 14 spiroaspertrione, 16 acaulone, 02 daphnepapytone; train = old 28 + 01, 03, 05, 07, 13, 15.
- 22:28 Phase 2: benchmarks/ts20/textbook.py (drawing with no coordinates: graph + float orders + RDKit stereo tags + face parity labels at half-bond centres; rotation-invariance test). embed.ts_conformers(stereo=labels).
  - Smoke finding: drawn 0.5 -> Pauling target 1.85 A (C-C), DFT forming C-C median 2.22 A; M0 comes out ~0.44 A short. Calibration is the main lever.
- 22:32 Garibaldi jobs dft/M0/M1 (48742524-6), then M0c/M2/M3 (48742530-2) on all 87 refs.
- 22:35 Phase 3: calibrate.py (half-bond length ratio per element pair, train papers only) -> tsff.TS_RATIO; src/lobile/tsff.py partial-bond FF v0 (MMFF94/UFF + half-bond + approach-angle terms).
- 22:38 sella_ts control: from exact DFT TS lobile holds 17/28 = raw Sella. No bug; 0.05 Å noise genuinely loses half the basins.
- 22:42 SPEED TEST (Samuel asked): EC2 m8azn.6xlarge vs garibaldi emb0709, same M0c job: 78 s vs 332 s; 4.3x per core, identical results. Compute moves to EC2 (i-0df224efbdcbaf3b9, self-terminates 08:50 PST).
- 22:55 FINDING: restrained GFN1 minimum started FROM the DFT TS sits 0.04-0.07 A (core) from it (DA, collinoketones, acaulone): the button's target is right; engines fail by starting in the wrong conformational basin (DA: twisted diene, 11.5 kcal/mol higher on the restrained surface). FIX: embed.ts_conformers(graph='product'|'both') embeds the forming ring as a ring; DA core 0.45 -> 0.044 A. Rerunning all engines + 'oracle' ceiling on EC2 (out3).
- 23:13 RERUN (EC2, product-graph embedding). CEILING ("oracle" = M0c restrained relax started from the DFT TS): core RMSD 0.08 A, heavy 0.13 A, 88% core<=0.25; GFN2 single point on it: 10/12 selectivity signs, MAE 1.3 kcal/mol vs DFT ddG (better than GFN2 at the DFT geometry itself: 8/12, 2.0). => the restrained-minimum + cheap-energy idea works when the conformer is right.
  Engines: heavy RMSD 1.6-2.6 A (wrong periphery conformer), selectivity 7-9/12 with large MAE. Remaining problem = conformer search under half-bond restraints. Next: CREST with constraints on EC2.
- 23:20 Bond-length criterion: at the ceiling every element pair except C-C is within 0.15 A 89-100% of the time; C-C forming bonds span 1.97-3.17 A in the DFT TSs (asynchronous DA, SN2, backside), so a uniform drawn 0.5 caps C-C at 37%. Float orders (draw the long one ~0.3) are the product answer; not used in the benchmark rule. M5 (CREST, GFN-FF, constrained, --legacy) running on EC2.
- 23:55 M5 done (CREST GFN-FF constrained, 76 s/TS): train core 0.26->0.20 A (57% <=0.25) but selectivity worse (4-6/12): GFN-FF/GFN1-ranked conformers are not the authors' lowest. Launched M6 (same, GFN2 ranking + relax) and oracle2 (GFN2 ceiling) on 2 EC2 boxes (second: m8azn.12xlarge i-030632de0ef2a0e7c, self-terminates 08:50).
- 00:05 M6 (M5 + GFN2 polish/rank): core 0.37 A, selectivity 6/12 (GFN2 SP). CREST does not help ranking.
- 00:10 RESULTS.md written; figures (fidelity, selectivity, overlay) rendered and checked.
- 00:20 Basin check (Sella GFN1 from button structures, EC2): M4 20/85, M6 25/84; older set 11/28 and 14/28 vs 17/28 control. First run crashed on a numpy bool in JSON; fixed and rerun.
- 00:22 TS minimize wired in the UI (button + key M -> server op tsmin); smoke-tested via server._run_job. MORNING.md drafted; gap log gets a ts20 section.
- 00:24 Search vs method: of 75 wrong-conformer TSs after CREST, GFN2 ranks 41 BELOW the authors' conformer (23 search misses). Pooling the authors' conformer with M4+M6 and taking the xTB minimum drops selectivity 10/12 -> 6/12. Bottleneck = xTB conformer ranking, not search; more search hurts. Written into RESULTS.md and MORNING.md.
- 00:27 AIMNet2 rescoring (EC2): agrees with GFN2 conformer ranking 26 vs 27 of 51 (M6 vs authors' conformer, GFN2 geometries). Softened the 'xTB is wrong' claim: published TS conformers may not be the lowest. Decisive test = DFT SPs on CREST conformers (~60). AIMNet2 covers only 4/12 pairs (Li/Na/K, radicals).
