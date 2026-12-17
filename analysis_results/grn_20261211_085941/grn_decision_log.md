# GRN (SCENIC) decision log - heart
**Inputs:** de_markers `analysis_results/de_markers_20261211_085439` (age_markers.csv, exploratory: almost nothing passed FDR; used as candidates), processed h5ad of 13 heart donors, age groups from `analysis_results/bubbletree_20261211_085325/age_groups.csv` (cut 53 y). Healthy = `normal` (1931,1940,1943,1945,1946,1950).

**Cell types run (8):** cardiomyocytes, endocardial cells, endothelial cells, fibroblasts, macrophages, pericytes, smooth muscle cells, neurons (>=2 donors per age group with >=20 cells, with age markers). Skipped: lymphatic, mast, t, nk (too few donors/group), adipocytes, monocytes, unknown. SMC and neurons are small (742 and 406 cells, 6 and 8 donors): treat as weak.

| cell type | cells x genes | donors | cap/donor | max/min donor | regulons (all) | regulons >=10 targets | run time | regulons with age p<0.05 (t or Spearman, all donors) |
|---|---|---|---|---|---|---|---|---|
| cardiomyocytes | 3795x5694 | 13 | 300 | 1.5 | 194 | 146 | 12 min | 13 |
| endocardial cells | 2397x4611 | 13 | 200 | 2.9 | 216 | 183 | 9 min | 10 |
| endothelial cells | 3732x3333 | 13 | 300 | 1.4 | 173 | 132 | 7 min | 8 |
| fibroblasts | 3900x4333 | 13 | 300 | 1.0 | 200 | 156 | 9 min | 7 |
| macrophages | 3896x4054 | 13 | 300 | 1.0 | 186 | 146 | 8 min | 5 |
| pericytes | 2531x2965 | 13 | 213 | 2.3 | 157 | 128 | 6 min | 6 |
| smooth muscle cells | 742x3512 | 6 | 200 | 2.9 | 158 | 137 | 7 min | 12 |
| neurons | 406x3257 | 8 | 200 | 3.6 | 156 | 141 | 6 min | 10 |

**Filters/seeds:** seed 0 for cell sampling and GRNBoost2/SCENIC (second seed 1 for cardiomyocytes only). Cap = lower quartile of donor cell counts, within 200-300 (upper limit 300 chosen to keep GRNBoost2/cisTarget run time down). Donors with <20 cells of the type dropped from that matrix. Log-normalized X; genes sharing a symbol summed on the expm1 scale then log1p; ENSG-only symbols dropped; genes kept if expressed in >=10% of cells, or TF in >=5%, or an age marker of that cell type (all markers present). Regulons with >=10 targets used for tests.
**Tests:** donor mean AUCell; Welch t-test and Mann-Whitney young vs old, Spearman vs age, all donors and healthy only; BH within cell type. Overlap: Fisher (greater) of regulon targets vs up+down age markers of that cell type, background = genes in the matrix. Spearman p for perfect rank correlation (n=6) set to the exact 2/n!.
**Hub rule (own choice):** padj_overlap<0.1, or p_overlap<0.05 with >=3 markers, or top 3 regulons by marker count with >=3 markers (`hub_reason`). No hubs in neurons or cardiomyocytes beyond NFIA.

**Seed stability (cardiomyocytes, seed 0 vs 1):** 146 vs 146 regulons (>=10 targets); 110 TFs in both; median Jaccard of target lists 0.21. Regulon membership is fairly stable, target lists only partly.
**Re-runs/changes:** cell cap first computed without upper limit (up to 542 cells/donor, ~6300 cells); lowered to 300 before running for speed. Fixed Spearman p=0 artefact. No other re-runs.
**Checks:** known TFs found: ERG/FLI1/SOX17/ETS1 (endothelial), ERG/FLI1 (endocardial), SPI1/MAF/CEBPB (macrophages), EBF1/TCF21/PRRX1 (fibroblasts), MEF2C/HAND2/TBX5 (cardiomyocytes, TBX5 only 11 targets), SOX10 (neurons). No regulon passes FDR for age activity (min t-test padj 0.41); ~5% nominal hits per cell type is what chance gives. FOS/CREB3L2 (pericytes) rise only in older diseased donors (not in healthy), so they are disease-driven, not age.
