# Pseudotime decision log (run pseudotime_20261212_014947)

**Folders.** de_markers `analysis_results/de_markers_20261212_003854` (same as the one GRN used; no gene passed FDR, so age markers are exploratory). GRN `analysis_results/grn_20261212_004623` (has hub_tfs.csv). Bubbletree `bubbletree_20261212_003719` (age_groups.csv).
**Young/old split (same as GRN):** heart young < 53 y, old >= 53 y (brain cut 50, not used, see below). Healthy = `normal` (heart) / `healthy` (brain). One sample per donor; tests are at donor level.
**GRN tag -> obs['cell_type']:** heart_cardiomyocytes->cardiomyocytes; heart_endocardial_cells->endocardial cells; heart_fibroblasts->fibroblasts; heart_macrophages->macrophages; heart_pericytes->pericytes; heart_smooth_muscle_cells->smooth muscle cells. (brain_astrocytes, brain_neurons, brain_oligodendrocytes, brain_oligodendrocyte_progenitor_cells: skipped.)

**Excluded donors.** Heart: Sample_1941, age 9, dilated cardiomyopathy. Next youngest is 27 (18-year gap; all other gaps between adults are <= 12), so it is a child among adults. Brain: none excluded (ages 34-68, no outlier). Disease, sex and cell counts were not used.

**Root donor (heart).** Sample_1945, 39 y, female, normal (youngest included healthy donor). Youngest included donor overall: Sample_1939, 27 y, male, diabetes; age gap 12 y. Only included donor younger than the root: 1939 (27 y, diabetes); it stays in all analyses but is not root because it is not healthy. Healthy heart donors: young 1945 (39), 1950 (40), 1940 (44); old 1931 (68), 1946 (71), 1943 (75).
**Brain: skipped entirely.** Only one healthy young donor (Sample_3458, 34 y, female, healthy; it would be the root, same age as the youngest, MS donor 3447), so no brain group meets "at least 2 healthy donors per age group". No brain Palantir run, no brain rows in the tables. Brain donors are 3447 (34, MS), 3458 (34, healthy), 3443 (35, MS), 3444 (50, MS), 3460/3455/3450 (61/64/68, healthy).

**Cells.** `unknown` cells and cells in any bubble with a flag in `celltype_labels.csv` were removed (the processed files have no `cell_type_flag` column, so flags were mapped per sample x Leiden cluster). This removes whole cardiomyocyte clusters of 1931, 1940 and part of 1936/1946 (flag `cm_smc_overlap_called_cardiomyocyte`), and macrophages of 1939 and 1946. Donors with < 20 cells of a type were dropped from that type. GRN did keep these flagged cells, so only part of the AUCell cells match (see `aucell_cells_matched_per_donor.csv`). Cap per donor = lower quartile of donor counts, clipped to 200-300, random seed 0 (as GRN).

| cell type | donors (healthy) | cells x HVGs | cap | largest/smallest donor | PCs | diffusion comps (multiscale) | root cell |
|---|---|---|---|---|---|---|---|
| cardiomyocytes | 10 (4) | 2895 x 2000 | 300 | 1.54 | 10 | 5 | 1945_TWCM-11-256_GACACGCCACCAGTTA |
| endocardial cells | 12 (6) | 3504 x 2000 | 300 | 1.47 | 10 | 8 | 1945_TWCM-11-256_CTCGTCATCTCGAGTA |
| fibroblasts | 12 (6) | 3600 x 2000 | 300 | 1.00 | 10 | 8 | 1945_TWCM-11-256_CTCTGGTGTAAGTGGC |
| macrophages | 10 (5) | 2988 x 2000 | 300 | 1.04 | 10 | 5 | 1945_TWCM-11-256_TATCTCATCTACTCAT |
| pericytes | 12 (6) | 2243 x 2000 | 203 | 1.90 | 10 | 2 | 1945_TWCM-11-256_CTCGGAGGTGCCTGTG |
| smooth muscle cells | 7 (6) | 801 x 2000 | 200 | 2.94 | 10 | 3 | 1945_TWCM-11-256_CAGATCAAGCTAGTGG |

Genes: intersection of genes present in all donors of that type (~14,000); XIST, TSIX and chrY genes removed (2-6); 2000 HVGs (seurat flavor, pooled cells, no donor batch key); PCA on scaled HVGs, 10 PCs from the variance elbow (curves flatten at ~0.3% per PC after PC10). 45-57 age markers per cell type ended up in the HVG set (not added on purpose). Seeds: cell sampling 0, PCA/UMAP 0, Palantir 0. No post-hoc reversal. No batch correction. All heart donors share one chemistry (10x 5' v1, one study); tissues are never pooled (brain is 3' v2). No reprogramming (Yamanaka) data exist here, none used.

**Donor grouping.** Share of the 30 nearest neighbours from the same donor (random mixing would give ~0.1): median per donor ranges 0.53-1.00 (cardiomyocytes), 0.17-0.87 (endocardial), 0.20-0.90 (fibroblasts), 0.17-0.97 (macrophages), 0.20-0.60 (pericytes), 0.23-0.60 (smooth muscle). Cells cluster strongly by donor, so every axis is mostly a donor-level ordering. In cardiomyocytes some donors are pure islands at the ends of the diffusion axes; in fibroblasts the highest pseudotime/DPT is a small island of cells.

**Re-runs.** None: each cell type was run once. An earlier plan for HVG count/PCs was not changed after seeing results. A first gene/regulon run crashed on a variable-name clash and was simply repeated.

Tests: Spearman of donor mean pseudotime vs age (exact permutation when n <= 8, 20,000 random permutations otherwise), leave-one-donor-out, Mann-Whitney young vs old. "Age trend consistent" = rho > 0 in all and healthy donors, leave-one-out always > 0, permutation p < 0.05 (all donors). Gene/regulon "consistent sign" = same sign in >= 80% of >= 5 donors. Descriptive only: root donor was chosen by age.

# Summary
- **Fibroblasts:** only axis with a trend: donor mean pseudotime vs age rho 0.76 (p=0.005; leave-one-out 0.71-0.81); healthy only rho 0.66 (p=0.18, n=6); Mann-Whitney p=0.07/0.10. But root stability is poor (alternative-root rho 0.11-0.29) and Palantir vs DPT rho is 0.50, so the order is fragile.
- **Cardiomyocytes, endocardial, macrophages, pericytes:** axis does not follow age (all-donor rho -0.04 to 0.12; healthy -0.14 to 0.54, none significant). **Smooth muscle:** positive (rho 0.61 all, 0.54 healthy) but not significant (p=0.17/0.30, 7 donors).
- Root stability: only cardiomyocytes is stable (rho 1.0 for all 4 alternative roots); for the others the worst alternative root gives rho between -0.44 and 0.11, i.e. unstable. Pseudotime correlates with total counts in cardiomyocytes (rho 0.49) and endocardial cells (0.38), so those axes may be partly technical.
- **Genes/regulons:** many genes and regulons have a consistent sign across donors (see tables), but because cells within a donor share a state axis this is not evidence for aging. For fibroblasts the strongest falling genes are DCN, GSN, IGFBP6, MFAP5; strongest regulons JUN (falls), KLF3 (falls), NFIB/FOXP1 (rise). Of age markers with a consistent sign, 17/27 (fibroblasts) match their age-marker direction; elsewhere matches are near chance (17/31 endocardial, 15/34 macrophages, 21/40 pericytes), except cardiomyocytes 37/49 and smooth muscle 25/30, whose axes do not clearly follow age.
- **Hub TFs (19):** fibroblasts: all 9 rise along the axis; 8/9 match the GRN direction (GATA6 is the exception: GRN says it falls), 7/9 have a consistent sign across donors and 6/9 both agree and are consistent (BCLAF1, BACH2, FOXP1, ARID5B, KLF9, ATF3); all 9 found in seed 1. Endocardial MXI1 and pericyte hubs (CHD1, STAT3, IRF2): no consistent sign, mostly disagree. Smooth muscle: 5/6 agree in direction, 2/6 with consistent sign. Non-fibroblast results are labeled "axis does not follow age" in the tables.
- **Unsure:** brain was not analysed (only one healthy young donor); flagged-cell removal changes which donors contribute cardiomyocytes/macrophages; rho tests have very few donors; and the root was age-selected, so none of this is independent evidence of an aging trajectory.
