# Boger/Houk 1,2,3-triazine and 1,2,3,5-tetrazine + amidine benchmark set

## Citation

Wu, Z.-C.; Houk, K. N.; Boger, D. L.; Svatunek, D. Mechanistic Insights into the Reaction of
Amidines with 1,2,3-Triazines and 1,2,3,5-Tetrazines. *J. Am. Chem. Soc.* **2022**, *144*,
10921–10928. DOI: [10.1021/jacs.2c03726](https://doi.org/10.1021/jacs.2c03726).
PMID 35666564, PMCID PMC9228069. Licence CC BY 4.0 (ACS AuthorChoice).

## Provenance

The files came from the PMC Open Access dataset on AWS (`s3://pmc-oa-opendata/PMC9228069.1/`,
public HTTPS at `https://pmc-oa-opendata.s3.amazonaws.com/PMC9228069.1/<file>`). The ACS and
PMC web URLs both returned bot-challenge HTML, so they were not used. Everything is in `raw/`:

| file | content |
|---|---|
| `raw/ja2c03726_si_001.pdf` | SI PDF, 59 pp. Methods on p. S32. Energies in Table S5 (p. S38–S39) and Table S4 (p. S36–S37) |
| `raw/ja2c03726_si_002.zip` | SI coordinates: 60 `.xyz` files of the lowest-energy conformers |
| `raw/PMC9228069.1.{pdf,txt,xml}` | Article full text |
| `raw/ja2c03726_000{4..8}.jpg` | Article figures 3–7. Figure 4 = `0005`, 5 = `0006`, 6 = `0007` carry the energy diagrams |

`xyz/` holds the 60 SI structures without changes to the coordinates. Each comment line was
rewritten to give the label, formula, level of theory, charge/multiplicity, E and G from the SI
table, ΔG recomputed from the SI tables, and the DOI. Two filename changes: the SI zip used
`TS_S7..TS_S10` and `IM_S1/IM_S2`, and these are now `TS-S7..`, `IM-S1..` to match the paper
text. All structures were checked: the atom count matches the header, and no two atoms are
closer than 1.0 Å. In the key TSs, the forming and breaking distances match the values printed
in Figures 4–6 (for example TS1 C–N 1.96, TS2 1.87, TS4 1.70/1.77, TS10 2.01, TS11 1.84,
TS13 1.67/1.70, TS6 2.10, TS8 2.12, TS9 2.07, TS15 2.07, TS16 2.40 Å).

## Level of theory

M06-2X-D3/def2-TZVP with SMD(acetonitrile), Gaussian 09 Rev D.01. These are optimisations with
frequencies: each TS has one imaginary frequency and each minimum has none. Free energies are at
298.15 K, with the quasi-harmonic entropy correction (frequencies below 100 cm⁻¹ raised to
100 cm⁻¹, GoodVibes). Conformers were searched with CREST 2.7.1 (iMTD-GC, GFN2-xTB), then
optimised at M06-2X-D3/def2-TZV-SMD and finally at def2-TZVP. The reported ΔG uses separated
reactants as the zero. Values marked * include a Skodje–Truhlar tunnelling correction (PyTUN),
applied as an apparent lowering of ΔG.

## Important chemistry caveat for a TS-builder benchmark

The paper reports that **no concerted Diels–Alder TS could be located** for either system. The
reaction goes by addition, then N2 loss, then 6π-electrocyclization. These structures are
therefore stepwise "formal IEDDA" TSs, not synchronous [4+2] TSs. The closest analogues to a
classic Boger cycloaddition/retro-DA sequence are the following:
- **TS2, TS11, TS-S8, TS-S10**: the second bond closes, giving the bicyclic [4+2] cycloadduct.
  One C–N bond is already formed and the other is partial (about 1.84–1.89 Å).
- **TS3, TS12**: retro-Diels–Alder N2 extrusion from the bicyclic adduct, with two breaking
  bonds. On G these sit just *below* the adduct (TS3 35.4 vs IM2 36.1; TS12 32.6 vs IM14 33.0),
  which is why the text calls them "barrierless".
- **TS4, TS13, TS-S1..S6**: N2 loss from the open-chain σ-adduct, with two partial bonds
  (C–N about 1.67–1.94 Å and N–N about 1.70–1.77 Å).

All species are closed-shell neutral singlets: **charge 0, multiplicity 1**. "Zwitterionic"
intermediates are zwitterionic only within the molecule.

## Species

| id | name | SMILES |
|---|---|---|
| 1 | 4,6-diphenyl-1,2,3,5-tetrazine | `c1ccc(cc1)-c1nc(nnn1)-c1ccccc1` |
| 3 | 5-nitro-1,2,3-triazine | `[O-][N+](=O)c1cnnnc1` |
| 2 | methyl 1,2,3-triazine-5-carboxylate | `COC(=O)c1cnnnc1` |
| 9 | methyl 4-methyl-1,2,3-triazine-5-carboxylate (identity taken from the 2/9 xyz geometries and Fig. S15) | `COC(=O)c1cnnnc1C` |
| 4c | benzamidine | `NC(=N)c1ccccc1` |
| 4a | 2-phenylacetamidine (no xyz or energy in the SI) | `NC(=N)Cc1ccccc1` |

## Transition states

"Reported ΔG" is the value printed in the article figures or text, or in SI Figs. S12, S13 and
S15. It is in kcal/mol and is measured from separated reactants (diene + amidine, plus N2 once
N2 has left). "Recomputed" is my own arithmetic on the SI Table S5/S4 free energies and is
included only as a consistency check. All values are at M06-2X-D3/def2-TZVP/SMD(MeCN), ΔG at
298 K. ΔG‡ is measured from the immediate precursor where the paper gives one.

| label | reaction step | diene + dienophile | reported ΔG (ΔG‡) | recomputed ΔG |
|---|---|---|---|---|
| TS1 | Amidine N attacks C4 of the tetrazine (rate-limiting), giving IM1 | 1 + 4c | 22.9 | 22.9 |
| TS2 | Second C–N bond closes, giving the bicyclic DA cycloadduct IM2 | 1 + 4c | 38.7 | 38.7 |
| TS3 | Retro-DA N2 loss from IM2, giving IM3 | 1 + 4c | 35.4 | 35.4 |
| TS4 | N2 loss from open adduct IM6, giving triene IM7 (lowest path) | 1 + 4c | 21.1 (8.9 from IM6) | 21.1 |
| TS5 | Intramolecular proton transfer IM8 ⇌ IM8′ | 1 + 4c | −39.6* (9.4*) | −38.9 (no tunnelling) |
| TS6 | 6π-Electrocyclization IM8 → IM3 | 1 + 4c | −36.7 (12.3) | −36.7 |
| TS7 | Proton transfer IM9 ⇌ IM10 | 1 + 4a | −39.3* | n/a (4a not tabulated) |
| TS8 | 6π-Electrocyclization IM9 → IM11 (favoured) | 1 + 4a | −39.2 | n/a |
| TS9 | 6π-Electrocyclization IM10 → IM12 | 1 + 4a | −36.6 (ΔΔG‡ = 2.6 vs TS8) | n/a |
| TS10 | Amidine N attacks C4 of the triazine (rate-limiting), giving IM13 | 3 + 4c | 17.2 | 17.2 |
| TS11 | Second C–N bond closes, giving bicyclic cycloadduct IM14 | 3 + 4c | 35.6 | 35.6 |
| TS12 | Retro-DA N2 loss from IM14, giving IM15 | 3 + 4c | 32.6 | 32.6 |
| TS13 | N2 loss from open adduct IM17, giving IM19 (lowest path) | 3 + 4c | 11.2 | 11.2 |
| TS14 | Proton transfer IM20 ⇌ IM21 | 3 + 4c | −47.8* | −47.3 (no tunnelling) |
| TS15 | 6π-Electrocyclization IM20 → IM15 (favoured) | 3 + 4c | −47.1 | −47.1 |
| TS16 | 6π-Electrocyclization IM21 → IM22 | 3 + 4c | −40.5 | −40.5 |
| TS-S1 | N2 loss from IM1 (Fig. S12) | 1 + 4c | 38.4 (21.9) | 38.4 |
| TS-S2 | N2 loss from IM4 (Fig. S12) | 1 + 4c | 28.9 (13.8) | 28.9 |
| TS-S3 | N2 loss from IM5 (Fig. S12) | 1 + 4c | 26.0 (9.7) | 26.0 |
| TS-S4 | N2 loss from tautomer IM13 (Fig. S13) | 3 + 4c | 29.9 | 29.9 |
| TS-S5 | N2 loss from tautomer IM16 (Fig. S13) | 3 + 4c | 13.9 | 13.9 |
| TS-S6 | N2 loss from tautomer IM18 (Fig. S13) | 3 + 4c | 13.3 | 13.3 |
| TS-S7 | Amidine N attacks C4, giving IM-S1 (KIE model) | 9 + 4c | 21.7 | 22.8 |
| TS-S8 | Second bond closes, giving the DA cycloadduct (KIE model) | 9 + 4c | 39.0 | 39.6 |
| TS-S9 | Amidine N attacks C4, giving IM-S2 (KIE model) | 2 + 4c | 20.8 | 20.8 |
| TS-S10 | Second bond closes, giving the DA cycloadduct (KIE model) | 2 + 4c | 39.3 | 39.3 |

The ΔG‡ values for TS-S1, TS-S2 and TS-S3 were matched to their precursors by arithmetic: IM1
16.5, IM4 15.1 and IM5 16.3 kcal/mol. For TS-S4 to TS-S6, the precursors (IM13, IM16, IM18)
were read off the Fig. S13 structure drawings. The text extraction of that figure is jumbled,
so treat the per-TS precursor as probable but unverified.

## Minima also provided (`xyz/`)

Reactants 1, 2, 3, 9, 4c. Products 5a, 5c, 7c, N2, NH3. Intermediates IM1–IM22, IM-S1 and
IM-S2. Each file's comment line carries ΔG where it could be recomputed.

## Uncertainties and discrepancies found

- **9 + 4c (TS-S7, IM-S1, TS-S8):** recomputing from Table S4 gives values 0.5–1.1 kcal/mol
  above those printed in Fig. S15 (22.8 / 12.3 / 39.6 vs 21.7 / 11.8 / 39.0). The cause is
  unknown. The 2 + 4c values match exactly.
- **IM21:** Figure 6C prints −57.8, but Table S5 gives −52.6. The text says IM20 is "considerably
  less stable than IM21", whereas Table S5 puts them within 0.3 kcal/mol (−52.4 vs −52.6). The
  figure value looks like a copy of IM19 (−57.8; Table S5 gives −57.6).
- Tunnelling-corrected values (*) are not part of the raw G. The uncorrected values recomputed
  here are listed next to them.
- No imaginary frequencies are included in the SI. The TS character is taken on the authors'
  statement and was not re-verified here.

## Related papers not used

Yang, Y.-F.; Yu, P.; Houk, K. N. *J. Am. Chem. Soc.* **2017**, *139*, 18213 (DOI
10.1021/jacs.7b08325, PMC6314813). This paper has concerted and zwitterionic TSs for
1,2,3-triazine + enamine IEDDA, which would be a source of genuinely concerted IEDDA TSs. Its
PMC open-data copy has no SI files, and the SI was not retrieved.
