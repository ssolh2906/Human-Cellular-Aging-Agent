# GRN (pySCENIC) decision log - heart only

**Inputs:** de_markers `analysis_results/de_markers_20261209_022513` (age_markers.csv, 542 exploratory candidates; almost none pass FDR). Heart only, 13 donors (young <55: 6; old: 7; healthy/normal 39,40,44 vs 68,71,75).
**Run:** `analysis_results/grn_20261209_022950`.

## Cell types
- Run (>=2 donors per age group with >=20 cells, and age markers): cardiomyocytes, endocardial cells, endothelial cells, fibroblasts, macrophages, pericytes, smooth muscle cells (4 young / 3 old donors; healthy 3 vs 2).
- Skipped: t/nk cells (only 3 markers, tiny donors), lymphatic, mast, monocytes, neurons (too few donors/cells for a healthy contrast, or few cells), adipocytes (no young donor), unknown.

## Matrices, seeds, filters
- Log-normalized X, symbols from var['symbol'], Ensembl-only symbols dropped, genes sharing a symbol summed. Genes kept: expressed in >=10% of the (capped) cells, plus all age markers of that cell type. Cap per donor = max(200, lower quartile of donor cell counts); random sampling, seed 0.
- GRNBoost2/AUCell seed 0 (`--workers 16`). Second seed (1) for cardiomyocytes only.

| cell type | cells x genes | cap/donor | largest/smallest donor | regulons | run time |
|---|---|---|---|---|---|
| cardiomyocytes | 6328 x 5449 | 544 | 2.8 | 143 (115 with >=10 targets) | 467 s (GRNBoost2 235, cisTarget 232) |
| endocardial cells | 2382 x 4319 | 200 | 3.5 | 136 (120 with >=10 targets) | 277 s (GRNBoost2 58, cisTarget 219) |
| endothelial cells | 6673 x 3153 | 587 | 3.9 | 104 (93 with >=10 targets) | 270 s (GRNBoost2 73, cisTarget 197) |
| fibroblasts | 8933 x 4060 | 722 | 1.4 | 120 (105 with >=10 targets) | 368 s (GRNBoost2 156, cisTarget 212) |
| macrophages | 5981 x 3855 | 482 | 1.4 | 129 (107 with >=10 targets) | 307 s (GRNBoost2 96, cisTarget 211) |
| pericytes | 2548 x 2713 | 213 | 2.0 | 79 (71 with >=10 targets) | 211 s (GRNBoost2 26, cisTarget 185) |
| smooth muscle cells | 839 x 2967 | 200 | 3.2 | 105 (95 with >=10 targets) | 211 s (GRNBoost2 15, cisTarget 196) |

## Seed stability (cardiomyocytes, seed 0 vs 1, same matrix)
- Regulons: 143 vs 134, 102 shared by name (with >=10 targets: 115 vs 108, 81 shared). Median target-set Jaccard of shared regulons 0.23: TFs are reproducible, exact target lists only partly.
- Donor-mean activity of shared regulons correlates well (median r 0.85), but age rho is less stable (rho-vs-rho 0.63). NFIA rho -0.57 -> -0.28, FOSL2 0.49 -> 0.26 in seed 1; SP4 0.70 -> 0.64. Treat cardiomyocyte age effects as weak.

## Tests
- Donor-level mean AUCell, regulons with >=10 targets. Welch t-test and Mann-Whitney (old vs young), Spearman vs age; all donors and healthy only; BH within cell type. **No regulon passes FDR<0.1** in any test; ~1-9 regulons per cell type have nominal p<0.05 (about what chance gives).
- Overlap: Fisher (greater) of regulon targets vs up+down age markers of that cell type, universe = genes in that cell type's matrix. Hub = >=3 markers in targets with Fisher p<0.05 (nominal, BH q is mostly >0.05), or top-10% target count with Spearman p<0.05. `holds_healthy` = same direction in healthy donors and |rho|>=0.5.
- Sanity: known TFs recovered (cardiomyocytes MEF2A/MEF2C/SRF/GATA6; endothelial/endocardial ERG, SOX17, FLI1; fibroblast TCF21, EBF1; macrophage SPI1, IRF8, RUNX1). GATA4/TBX5/NKX2-5 had no regulon in cardiomyocytes.

## Re-runs / checks
- Added seed-1 re-run of cardiomyocytes (stability). No matrix was re-built. Leave-one-donor-out and drop-donor-1941 (age 9, DCM) Spearman checks added to hub_tfs.csv (`loo_same_sign`, `rho_no1941`).
- Donor plots viewed (output/grn_top_regulons_donor.png). Several fibroblast/pericyte effects are pulled by a few high old donors (1943, 1931, 1936).

## Post-run fix (by hand, 2026-12-09)
`run_celloracle.py` needs `direction_activity`, `activity_change_all` and `holds_healthy_only`, which this run did not write. They were added to `hub_tfs.csv` from its own columns, with the definitions used by the 2026-12-06 GRN run: direction from the sign of `diff_old_minus_young_all`; `activity_change_all` = `t_p_all` or `spearman_p_all` < 0.05; `holds_healthy_only` = `activity_change_all`, same sign in healthy donors, and `t_p_healthy` or `spearman_p_healthy` < 0.05. The table as the agent wrote it is kept as `hub_tfs_as_written.csv`. No other value changed.
