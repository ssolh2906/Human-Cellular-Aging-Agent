# GRN (pySCENIC) decision log, run grn_20261212_004623

Inputs: age markers from `analysis_results/de_markers_20261212_003854` (exploratory, almost none passed FDR; used as candidates). Age groups from `bubbletree_20261212_003719/age_groups.csv`. Tissues analysed separately (brain 7 donors, heart 13).

## Cell types
Run (>=2 donors per age group with >=20 cells, and age markers): brain astrocytes, neurons, oligodendrocytes, OPCs; heart cardiomyocytes, endocardial cells, fibroblasts, macrophages, pericytes, smooth muscle cells.
Skipped: brain phagocytes (1 marker, 2 young donors), heart T cells, lymphatic, mast, neurons (few cells/donors, small), NK, adipocytes, monocytes, all `unknown`; brain B/T/endothelial (<2 donors per group).
Donors with <20 cells of a type were left out of that matrix.

## Matrices (log-normalized X, symbols, duplicates summed, Ensembl-only symbols dropped; genes in >=10% cells + age markers (>=10 cells) + all TFs passing the filter)
Cap per donor = lower quartile of donor cell counts, min 200, max 300 (max for run time); random, seed 0. Union of genes across donors (missing = 0).

| cell type | cells x genes | TFs in matrix | cap/donor | largest/smallest donor | regulons (>=10 targets) | with age-linked activity (p<0.05) | hubs | SCENIC min |
|---|---|---|---|---|---|---|---|---|
| heart fibroblasts | 3900 x 3947 | 395 | 300 | 1.0 | 112 | 9 | 9 | 5.9 |
| heart endocardial cells | 3900 x 3583 | 366 | 300 | 1.0 | 105 | 1 | 1 | 5.4 |
| heart cardiomyocytes | 3795 x 5407 | 560 | 300 | 1.5 | 113 | 11 | 0 | 10.4 |
| brain oligodendrocytes | 1944 x 1683 | 139 | 300 | 2.1 | 42 | 2 | 0 | 3.0 |
| brain astrocytes | 1822 x 3103 | 286 | 276 | 1.3 | 68 | 5 | 1 | 3.9 |
| brain neurons | 2100 x 5985 | 481 | 300 | 1.0 | 97 | 45 | 7 | 7.9 |
| brain oligodendrocyte progenitor cells | 1271 x 3055 | 267 | 200 | 2.2 | 73 | 5 | 1 | 3.8 |
| heart pericytes | 2556 x 2693 | 282 | 214 | 2.0 | 82 | 5 | 3 | 4.0 |
| heart macrophages | 3900 x 3774 | 369 | 300 | 1.0 | 97 | 7 | 0 | 5.5 |
| heart smooth muscle cells | 801 x 3281 | 337 | 200 | 2.9 | 101 | 6 | 6 | 4.0 |

## Seeds, filters
SCENIC seed 0 for all (8 workers). Re-run: heart fibroblasts, seed 1 (`heart_fibroblasts_seed1`, same matrix): 112 vs 115 regulons, 95 found in both; median target-set Jaccard of shared regulons 0.27. All 9 fibroblast hub TFs were found again. Run time seed 1: 6.0 min.
Tests: Welch t-test (also Mann-Whitney in table) young vs old on donor means, Spearman vs age, BH within cell type (nothing significant after BH except 36 Spearman tests, which are mostly brain neurons). Healthy = `normal` (heart) / `healthy` (brain).
Overlap: Fisher (one-sided) of regulon targets vs age markers (up+down) of that tissue and cell type, background = genes in the matrix. Only 2 regulons pass BH (heart fibroblasts: CHD1, FOSL2; smooth muscle also 2).
Hub rule: (>=2 age markers among targets and Fisher p<0.05) OR (regulon size in top 10% of the cell type and activity changes with age, p<0.05 t-test or Spearman). `loo_stable` = Spearman sign stays when any one donor is left out.

## Caveats
- Brain healthy-only is not possible (only 1 healthy young donor). `holds_healthy_only` set to False for brain; the brain healthy Spearman (n=4) is not meaningful. Brain age is mixed with MS and sex (young = all female, 2 of 3 MS), so the many brain neuron activity changes (45 of 97 regulons) are probably confounded; top ones are driven by the youngest donors.
- Heart healthy-only has 3 vs 3 donors, low power.
- SOX10, OLIG2 are not in the data at all (not in the raw gene list), so the oligodendrocyte check could not be done (OLIG1, ST18, QKI are in the matrix but only TCF4/NFIA-type regulons were kept; no oligodendrocyte-specific TF regulon). Other expected TFs found: TBX5, NKX2-5, MEF2C (cardiomyocytes); ERG, FLI1, GATA2 (endocardial); EBF1, GATA6, NFIA (fibroblasts); SPI1, IRF8 (macrophages); NFIA/NFIB (astrocytes); TBX18 (smooth muscle).
- Most large regulons (NFIA, FOXO3, KLF12, ZBTB20) appear in many cell types, a known GRNBoost2 feature.
- Seed stability moderate: regulon sets overlap ~85%, but target lists differ (Jaccard ~0.27).
