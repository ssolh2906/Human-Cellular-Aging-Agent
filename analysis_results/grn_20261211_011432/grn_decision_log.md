# GRN (SCENIC) decision log, brain + heart (run 20261211_004759)

**Inputs.** de_markers folder `analysis_results/de_markers_20261211_005715` (log read: markers are exploratory, almost none pass FDR). Cell-type-specific markers from `age_markers_per_celltype.csv` (up/down per cell type). Age groups from `analysis_results/bubbletree_20261211_005533/age_groups.csv`. Tissues analysed separately; healthy = `normal` (heart) / `healthy` (brain).

**Cell types run (11).** Brain: astrocytes, neurons, oligodendrocytes, OPC. Heart: cardiomyocytes, endocardial, endothelial, fibroblasts, macrophages, pericytes, smooth muscle. All have >=2 donors with >=20 cells in both age groups and 88-185 markers.
**Skipped:** brain phagocytes (9 markers, only 2 old donors), brain endothelial (no old donors); heart lymphatic (2 young donors), mast cells, t cells (7 markers), heart neurons (small, <=40 markers, 467 cells), NK/adipocytes (no markers, <2 young donors). Mast, T, lymphatic and heart neurons were skipped for few markers/cells and time, not because they failed.

**Matrices.** Log-normalized X, donors with >=20 cells of the type, random cap per donor (seed 0) = min(max(200, lower quartile of donor counts), 400). The 400 ceiling is only for run time. Genes: symbols, ENSG-only symbols dropped, shared symbols summed (in expm1 space, back to log1p). Genes missing from one donor's file are set to 0. Keep genes in >=10% of cells, plus all age markers, plus TFs in >=5% of cells.

| tag | cells | genes | TFs | markers in matrix | cap | max cells/donor | min cells/donor | largest/smallest donor | regulons (all) | run time s |
|---|---|---|---|---|---|---|---|---|---|---|
| brain_astrocytes | 1817 | 3607 | 529 | 176 | 275 | 275 | 213 | 1.3 | 153 | 260 |
| brain_neurons | 2800 | 7711 | 863 | 185 | 400 | 400 | 400 | 1.0 | 211 | 457 |
| brain_oligodendrocytes | 2544 | 1959 | 304 | 88 | 400 | 400 | 144 | 2.8 | 80 | 200 |
| brain_oligodendrocyte_progenitor_cells | 1085 | 3722 | 530 | 131 | 200 | 200 | 90 | 2.2 | 142 | 249 |
| heart_cardiomyocytes | 4888 | 5720 | 819 | 83 | 400 | 400 | 195 | 2.1 | 212 | 459 |
| heart_endocardial_cells | 2385 | 4666 | 746 | 46 | 200 | 200 | 57 | 3.5 | 196 | 323 |
| heart_endothelial_cells | 4832 | 3399 | 581 | 113 | 400 | 400 | 208 | 1.9 | 167 | 300 |
| heart_fibroblasts | 5200 | 4342 | 700 | 109 | 400 | 400 | 400 | 1.0 | 190 | 367 |
| heart_macrophages | 5059 | 4111 | 634 | 103 | 400 | 400 | 259 | 1.5 | 185 | 345 |
| heart_pericytes | 2550 | 2948 | 526 | 88 | 213 | 213 | 108 | 2.0 | 153 | 256 |
| heart_smooth_muscle_cells | 872 | 3505 | 601 | 143 | 200 | 200 | 62 | 3.2 | 174 | 258 |

(`regulons (all)` is the count from run_scenic.py; the tests use regulons with >=10 targets: 1513 in total.)

**Seeds / filters.** GRNBoost2 + AUCell seed 0, 16 workers, both ranking DBs. Donor mean AUCell over the capped cells. Welch t-test + Mann-Whitney (young vs old), Spearman with age, all donors and healthy only; BH within each cell type. Brain healthy-only has 1 young donor, so no t-test (NaN) and Spearman uses 4 donors (34, 61, 64, 68). Overlap: one-sided Fisher, regulon targets vs up+down markers present in the matrix, universe = matrix genes, BH per cell type.
**Hub rule (mine):** (>=3 markers and p_overlap<0.05) OR (>=5 markers and top 5 by marker count in the cell type) OR (activity changes with age, >=3 markers, regulon in the top quartile by size). Extra hub_tfs columns `loo_*` = Spearman sign / min |rho| after dropping each donor.

**Stability.** heart_fibroblasts re-run with GRNBoost2 seed 1 (same cells, name `heart_fibroblasts_seed1`): 122 of 158 regulons (seed 0, >=10 targets) also found with seed 1 (153 in seed 1). Median target Jaccard of shared regulons 0.27: TF identity fairly stable, exact target lists are not. Not checked for other cell types. Seed-1 files are not used in the tests.

**Re-runs / checks.** No SCENIC re-runs apart from the seed check. No regulon passes BH<0.05 for overlap, so hubs are nominal; no regulon activity test passes BH<0.1 either. Known TFs found: ERG/SOX17/FLI1 (endothelial), ERG/NFATC1 (endocardial), SPI1/IRF8/MAF (macrophages), MEF2A/HAND2/NKX2-5 (cardiomyocytes), NR2F2 (pericytes), NFIA/NFIB (astrocytes), SATB2 (neurons). Not found: TCF21 (fibroblasts; edges but no motif-supported regulon), OLIG2/SOX10 (not in the processed gene lists at all, so absent from brain oligodendrocyte and OPC matrices), MYOCD/SRF (SMC).
Plot `output/grn_top_regulons_by_age.png` viewed: brain astrocyte JUN/ATF4 decline relies on one young healthy donor (3458); brain young group is mostly MS (age and disease mixed). Heart SMC increases (THRB, KLF3, SOX6) look consistent but rest on 8 donors.
