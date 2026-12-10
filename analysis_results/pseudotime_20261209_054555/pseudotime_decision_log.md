# Pseudotime decision log (heart only, age-anchored coordinate for perturbation)

**Inputs.** GRN `analysis_results/grn_20261209_022950` (has hub_tfs.csv). Age markers: `analysis_results/de_markers_20261209_022513` = the folder named in the GRN log (same one). Its log says no gene passed FDR robustly, so the markers are exploratory. Output: `analysis_results/pseudotime_20261209_054555`. Brain skipped.
**Split.** Same as GRN: young <55, old >=55. Sample_1941 (age 9, DCM) excluded from everything. 12 donors: young 1939(27, diabetes), 1945, 1950, 1940 (healthy 39/40/44), 1933(53); old 1932, 1936, 1935, 1934, 1931, 1946, 1943 (healthy 68/71/75). Youngest included donor checked against metadata: **Sample_1939, age 27, diabetes** = root donor (age-anchored; age tests are descriptive only).
**Note.** `obs['cell_type_flag']` does not exist in the processed files; flags were taken from `de_markers/celltype_labels.csv` (flag per bubble) and `unknown` was dropped (same cells as the DE stage).

## Groups
GRN tag -> obs['cell_type'] (1:1, no merges): cardiomyocytes, endocardial_cells -> 'endocardial cells', endothelial_cells -> 'endothelial cells', fibroblasts, macrophages, pericytes.
Run: cardiomyocytes (11 donors; no donor 1950 cells >=20; healthy 2 young/3 old), endocardial, endothelial, fibroblasts, pericytes (12 donors, healthy 3/3).
**Skipped: macrophages** (only 8 donors >=20 cells after flag/unknown removal; healthy young donors = 1 < 2). Hub TFs listed for macrophages and smooth muscle cells in hub_tfs.csv were therefore not tested (SMC is not on the task list).

## Matrices
Genes common to all donors (13,981), log-normalized X as is, counts layer from processed files (checked: identical for all cells). Cap per donor = max(200, lower quartile of donor cell counts), random choice, seed 0 (cell sampling) and seed 0 (Palantir).
| cell type | cells | cap | max/min donor | PCs (cum. var) | multiscale DCs | age markers in HVG |
|---|---|---|---|---|---|---|
| cardiomyocytes | 6045 | 619 | 3.2 | 10 (5.8%) | 5 | 39/103 |
| endocardial | 2182 | 200 | 3.5 | 10 (6.3%) | 8 | 15/29 |
| endothelial | 5726 | 547 | 3.6 | 10 (5.9%) | 6 | 23/47 |
| fibroblasts | 7869 | 684 | 1.3 | 14 (6.4%) | 7 | 72/168 |
| pericytes | 2245 | 203 | 1.9 | 10 (5.3%) | 2 | 45/74 |
2000 HVGs (seurat flavour) per cell type; XIST/TSIX and chrY genes removed first (only XIST, TSIX were present). Age markers were not added; the ones in the HVG set got there on their own (counts above), so the space is not fully age-blind. PCs: elbow, floor 10 (variance per PC is small and flat). No donor correction.
Roots (medoid of Sample_1939 in multiscale space): cardiomyocytes ...GGCGACTGTCTAAACC, endocardial ...GTTCATTCATGCGCAC, endothelial ...ACATACGCACATTAGC, fibroblasts ...TAGTTGGTCATCGGAT, pericytes ...CTCTACGGTTCCATGA. `pseudotime_age` / `dpt_pseudotime_age` = raw Palantir / DPT values. **No reversal or reorientation was applied.**

## Donor separation
UMAPs (output/umap_donor_*.png) show cardiomyocytes and fibroblasts clustering mostly by donor; median share of same-donor neighbours among 30 (chance ~0.1): cardiomyocytes 0.83, fibroblasts 0.63, endocardial 0.43, pericytes 0.37, endothelial 0.33. So the cardiomyocyte and fibroblast axes are mainly a donor-level ordering. Endothelial and pericyte axes are driven by a small set of outlier cells (endothelial: ~48 cells at pseudotime ~1 in a separate island, mixed donors).

## Results
Root stability (Spearman of 4 alt. roots vs main): 1.0 for all, except cardiomyocytes min 0.76 and pericytes min -0.56 (unstable). Palantir vs DPT: cardiomyocytes 0.90, endocardial 0.85, fibroblasts 0.78, endothelial 0.72, pericytes 0.21. Correlation with total_counts/pct_mt: |rho| <= 0.22 in all (largest: pericytes counts 0.22, fibroblasts 0.17, cardiomyocytes mt 0.18).
Donor-level age tests: no cell type passes (all-donor p 0.14-0.51). Only pericytes healthy-only gives rho 0.89, p 0.03, but its axis is unstable (root rho -0.56, DPT 0.21), all-donor p=0.14, so not counted. All cell types labelled "axis does not follow age" in genes/regulons/hub tables.
Gene/regulon tests: per-donor Spearman, summarized across donors (consistent = same sign in >=80% of donors, >=5 donors). No MAGIC. AUCell only covers SCENIC-sampled cells; matched cells: cardiomyocytes 3105/6328, endocardial 1500/2382, endothelial 4129/6673, fibroblasts 5867/8933, pericytes 1131/2548 (per donor in the regulon table). Genes with no symbol remain as Ensembl IDs.
Counts-layer check: all non-negative integers and equal to the processed files' counts. The extra "per-cell sum of counts > sum of X" check fails for many cells (e.g. 60% of endothelial) because log1p of CP10k of a single count is above 1 for low-depth cells; this is not a mismatch in counts.

## Re-runs
None: every cell type ran once (seed 0). Nothing tuned after seeing ages. Reprogramming (Yamanaka) trajectories: no such samples; not looked for.
