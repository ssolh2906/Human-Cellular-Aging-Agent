# GRN (pySCENIC) decision log – heart

**Inputs.** Age markers: `analysis_results/de_markers_20261206_162541/age_markers.csv` (the log says almost nothing passed FDR, so markers are candidates). Per cell type I used genes whose `cell_types_all_donors` lists that cell type (nominal p<0.05, |log2FC|>=0.5), direction = sign of old-vs-young log2FC in that cell type's DE table; 28 markers with Ensembl-ID-only symbols dropped. Heart only (13 donors, brain skipped). Young/old = `age_group` (53-yo diabetic donor is "young"); healthy = disease_status `normal` (39,40,44 vs 68,71,75).

**Cell types run (6):** cardiomyocytes, endocardial, endothelial, fibroblasts, macrophages, pericytes (>=6 young/7 old donors, all >=20 cells in most donors, many markers). **Skipped:** T, NK, mast, lymphatic, smooth muscle (<=~800 cells in total, 2-3 donors/group, too few for GRNBoost2); neurons (small, glia/Schwann-like, median ~29 cells per donor); adipocytes, monocytes (1 donor in a group).

**Matrices** (log-normalized X; symbols; Ensembl-only symbols dropped; shared symbols summed; genes in >=10% of cells + all age markers; seed 0 for cell sampling):

| cell type | cells x genes | cap/donor | max/min donor | TFs in matrix | markers |
|---|---|---|---|---|---|
| cardiomyocytes | 6369 x 5434 | 548 | 2.8 | 570 | 70 |
| endocardial cells | 2366 x 4358 | 200 | 3.6 | 451 | 68 |
| endothelial cells | 6695 x 3175 | 585 | 3.0 | 334 | 85 |
| fibroblasts | 8228 x 4034 | 653 | 1.3 | 407 | 135 |
| macrophages | 5943 x 3852 | 484 | 1.4 | 380 | 79 |
| pericytes | 2579 x 2728 | 209 | 1.9 | 295 | 86 |

Cap = lower quartile of donor cell counts, min 200 (endocardial: one donor has only 56 cells). TFs that pass the 10% filter are kept; TFs below it (e.g. GATA4, SRF in cardiomyocytes) are not in the matrix.

**Seeds/settings.** GRNBoost2/AUCell seed 0, 16 workers; run_scenic.py unchanged. Regulons with >=10 targets kept. Donor-level tests: pooled-variance t-test and Mann-Whitney (young vs old), Spearman vs age, all donors and healthy only, BH within cell type. Overlap: Fisher (greater) vs genes in that cell type's matrix; hub = overlap p<0.05 with >=3 markers, or >=6 markers, or top-10% size with >=3 markers.

**Regulons (>=10 targets / total) and run time:**
- cardiomyocytes: 117 / 141, 9.4 min
- endocardial cells: 125 / 135, 5.8 min
- endothelial cells: 89 / 107, 5.7 min
- fibroblasts: 100 / 123, 7.3 min
- macrophages: 97 / 112, 6.5 min
- pericytes: 84 / 93, 4.5 min

**Seed check (cardiomyocytes, seed 1, name `cardiomyocytes_seed1`, 9.6 min):** 141 vs 142 regulons, 106 shared; median target-set Jaccard of shared regulons 0.22 (targets are only moderately stable). Age effects (Spearman rho) correlate between seeds (rho=0.77), but of the 12 nominally age-changing regulons in seed 0 only 4 (ETV1, FOSL2, THRB, YY1) are nominal in seed 1; KLF9 and SETDB1 did not replicate. Main results use seed 0.

**Sanity check.** Known TFs found as regulons: cardiomyocytes TBX5, MEF2A/C, NKX2-5, HAND2, TEAD1 (GATA4 filtered out); endothelial ERG, SOX17, FLI1, GATA2, TAL1; fibroblasts TCF21, EBF1, PRRX1, GLI3; macrophages SPI1, IRF8, MAFB; endocardial ERG, NFATC1, FLI1. Pipeline looks sound.

**Checks / re-runs.** Leave-one-donor-out, dropping DCM donors, dropping diabetic donors for all 32 nominal regulons (columns in `regulon_age_tests.csv`, `hub_tfs.csv`). Seed-1 cardiomyocyte re-run as above. Nothing else was re-run. Plot: `top_regulons_donor_level.png`.

**Caveats.** Only one regulon passes FDR for age activity (fibroblast MEIS1, padj 0.011 all donors; not significant on healthy only). Overlap FDR<0.05 only for fibroblast FOSL2 and NFIL3. The FOSL2/NFIL3 targets are mostly immediate-early/stress genes (NR4A1/2/3, ZNF331, ELL2, NDRG1), which can reflect tissue handling or agonal state, not ageing. Age and disease overlap; only 6 healthy donors. Everything is exploratory.
