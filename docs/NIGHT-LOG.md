# Night log 2026-12-12 → 13

- 22:05 start; plan in docs/NIGHT-PLAN.md
- 22:18 Phase 1 done: 59 DFT TS references from 18 of 20 papers (blocks → refs.json, pairs.json, 12 competing pairs).
  - BUG FIXED (lobile): open-shell Wiberg orders from tblite were mis-reshaped ((2,n,n) buffer read as (n,n,2)); every radical WBO was garbage. Test added.
  - Extractor: page headers "N of M" / "7. DFT Calculation" split the spiroaspertrione TS across pages (gave a 38-H "molecule"); fixed.
  - Forming-bond rule: WBO>=0.08, 1.15<=d/rcov<=1.75, not 1,3 (unless a stretched 3-ring bond), H only if not bonded elsewhere, plus a backside-nucleophile rule for SN2/SN1-like breaking bonds (glauconic, pseudolaric).
  - Open: daphnepapytone "TS" xyz have the hydride already on C (1.11 Å); reacting bonds unclear → no fidelity pairs. Asynchronous DA (acaulone, lugdunomycin) only get the short bond.
