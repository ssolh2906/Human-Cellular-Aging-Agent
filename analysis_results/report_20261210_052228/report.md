# Human cellular aging: pipeline report

Run `20261210_052228`, built 2026-12-10 07:50. Every result here is exploratory: few donors, age overlaps with disease, and see each stage's log for what passed multiple-testing correction.

| Stage | Results folder | Source |
|---|---|---|
| qc | `analysis_results/qc_20261210_052247` | run |
| bubbletree | `analysis_results/bubbletree_20261210_053010` | run |
| de_markers | `analysis_results/de_markers_20261210_053159` | run |
| grn | `analysis_results/grn_20261210_053940` | run |
| pseudotime | `analysis_results/pseudotime_20261210_064852` | run |
| perturbation | `analysis_results/perturbation_20261210_065524` | run |
| scgpt | `analysis_results/scgpt_20261210_072842` | run |
| validation | `analysis_results/validation_20261210_074912` | run |

## 1. QC and normalization

_Cells kept per sample._ Folder: `analysis_results/qc_20261210_052247`

![fig2_qc_cells](figures/qc_fig2_qc_cells.png)

### Decision log (`qc_decision_log.md`)

#### QC decision log (stage qc)

| sample | age | tissue | format | cells before | cells after | doublets removed | genes kept | thresholds | PCs (neighbors) | status |
|---|---|---|---|---|---|---|---|---|---|---|
| 1931 | 68 | heart | 10x 5' v1 | 8763 | 8739 | 15 | 16286 | genes>=500, counts>=500, mt<5.0% | 24 (20) | ok |
| 1932 | 58 | heart | 10x 5' v1 | 5431 | 5400 | 20 | 16601 | genes>=500, counts>=500, mt<5.0% | 21 (20) | ok |
| 1933 | 53 | heart | 10x 5' v1 | 1744 | 1741 | 3 | 14862 | genes>=500, counts>=500, mt<5.0% | 18 (15) | ok |
| 1934 | 62 | heart | 10x 5' v1 | 3849 | 3847 | 2 | 15680 | genes>=500, counts>=500, mt<5.0% | 22 (15) | ok |
| 1935 | 61 | heart | 10x 5' v1 | 2798 | 2797 | 1 | 15156 | genes>=500, counts>=500, mt<5.0% | 22 (15) | ok |
| 1936 | 60 | heart | 10x 5' v1 | 3965 | 3959 | 2 | 15448 | genes>=500, counts>=500, mt<5.0% | 17 (15) | ok |
| 1939 | 27 | heart | 10x 5' v1 | 11813 | 11787 | 21 | 16741 | genes>=500, counts>=500, mt<5.0% | 25 (20) | ok |
| 1940 | 44 | heart | 10x 5' v1 | 3967 | 3963 | 2 | 15647 | genes>=500, counts>=500, mt<5.0% | 22 (15) | ok |
| 1941 | 9 | heart | 10x 5' v1 | 5337 | 5327 | 9 | 16331 | genes>=500, counts>=500, mt<5.0% | 22 (20) | ok |
| 1943 | 75 | heart | 10x 5' v1 | 5535 | 5526 | 8 | 16446 | genes>=500, counts>=500, mt<5.0% | 27 (20) | ok |
| 1945 | 39 | heart | 10x 5' v1 | 5899 | 5893 | 3 | 15952 | genes>=500, counts>=500, mt<5.0% | 21 (20) | ok |
| 1946 | 71 | heart | 10x 5' v1 | 8869 | 8851 | 15 | 16595 | genes>=500, counts>=500, mt<5.0% | 24 (20) | ok |
| 1950 | 40 | heart | 10x 5' v1 | 2899 | 2894 | 2 | 15412 | genes>=500, counts>=500, mt<5.0% | 20 (15) | ok |
| 3443 | 35 | brain | 10x 3' v2 | 24241 | 4927 | 4 | 22184 | genes>=400, counts>=500, mt<10.0% | 15 (15) | ok |
| 3444 | 50 | brain | 10x 3' v2 | 6618 | 1941 | 9 | 21524 | genes>=400, counts>=500, mt<10.0% | 15 (15) | ok |
| 3447 | 34 | brain | 10x 3' v2 | 80129 | 6311 | 2 | 23497 | genes>=400, counts>=500, mt<10.0% | 15 (20) | ok |
| 3450 | 68 | brain | 10x 3' v2 | 74513 | 3491 | 70 | 23837 | genes>=400, counts>=500, mt<10.0% | 15 (15) | ok |
| 3455 | 64 | brain | 10x 3' v2 | 35988 | 4704 | 86 | 22703 | genes>=400, counts>=500, mt<10.0% | 15 (15) | ok |
| 3458 | 34 | brain | 10x 3' v2 | 24185 | 2919 | 18 | 23795 | genes>=400, counts>=500, mt<10.0% | 15 (15) | ok |
| 3460 | 61 | brain | 10x 3' v2 | 47755 | 2765 | 13 | 20442 | genes>=400, counts>=500, mt<10.0% | 15 (15) | ok |

All: genes in ≥3 cells kept; Scrublet (random_state=0) on raw counts after cell filter; normalize 1e4 + log1p; 3000 HVGs (seurat), PCA (50 comps, on a scaled copy of the HVGs, X untouched), neighbors, UMAP, all random_state=0. PCs picked from the variance-ratio elbow (rule: PCs with variance > 1.5× tail median, clamped 15–40); neighbors 15 (<5000 cells) or 20.

##### Skipped / not done
- Heart samples (all 13) arrived already filtered (every cell ≥~950 counts, ≥~620 genes, ≤~10k counts, mito ~0.3% median, nucleus-like). Cell filter was kept only as a safety net (mito <5%), so it removed almost nothing. Their X was raw integer counts, so they were normalized once.
- No sample was pre-normalized (all X integer, no negatives, no layers/obsm).
- Brain samples were unfiltered droplets (most cells ~100 counts, empty/ambient); the genes≥400 / counts≥500 cut removes 80-96% of barcodes, chosen from the bimodal log-genes histograms (3444, 3447, 3450, 3460 viewed).

##### Re-runs
- Thresholds were settled on exploratory plots before the batch run; first full run was final. No sample re-run. Doublet rates were all ≤2% (no sample near 20%); histograms for 4 samples looked unimodal with a thin tail.

##### Caveats
- Doublet rates are very low (heart ~0.1–0.4%), likely because the data were pre-cleaned; Scrublet's automatic threshold may under-call.
- obs QC columns (n_genes_by_counts, pct_counts_*) were computed before filtering, on all genes.
- Brain cut-offs are one common setting; borderline nuclei at 400–600 genes may be low quality in some donors.

## 2. Clustering and young/old grouping

_Heart donors by age and disease, with the young/old split._ Folder: `analysis_results/bubbletree_20261210_053010`

![fig1_donors](figures/bubbletree_fig1_donors.png)

### Decision log (`bubbletree_decision_log.md`)

#### Bubbletree decision log (run 20261210_052228)

QC folder used: analysis_results/qc_20261210_052247. Tree folder (run_dir): `/app/analysis/bubbletree_20261210_053023`

##### Age grouping
Single age cut: young < 50, old >= 50 (`age_cut`=50). It sits in the largest gap of the pooled donor ages (44 to 50, none between 44 and 50; 20 donors: 8 young, 12 old). Same cut for heart and brain, so tissue is not split by age, but age is confounded with study/tissue and disease:
- Heart: young 5 (2 diseased: age 9 DCM, 27 diabetes; 3 healthy), old 8 (5 diseased, 3 healthy). Only 2 young donors are diseased, and the age-9 donor is far from all others.
- Brain: young 3 (all but 3458 are MS), old 4 (3444 MS, other 3 healthy). MS is mostly in the young group.
- Heart (5' v1, nuclei-like) and brain (3' v2) are different studies, so tissue/batch cannot be separated from age within a tissue. One age group per donor, so the tree composition per sample is 100% one group.

##### Samples

| sample | age | tissue | age group | resolution | bubbles | largest bubble (% cells) | status |
|---|---|---|---|---|---|---|---|
| Sample_1931 | 68 | heart | old | 0.5 | 11 | 20.6 | ok |
| Sample_3444 | 50 | brain | old | 0.5 | 11 | 19.8 | ok |
| Sample_1933 | 53 | heart | old | 0.5 | 13 | 25.6 | ok (has tiny bubble, n=10) |
| Sample_1932 | 58 | heart | old | 0.5 | 14 | 32.4 | ok |
| Sample_1934 | 62 | heart | old | 0.5 | 13 | 18.0 | ok (has tiny bubble, n=14) |
| Sample_1935 | 61 | heart | old | 0.5 | 15 | 21.5 | ok |
| Sample_1936 | 60 | heart | old | 0.8 | 14 | 31.4 | ok (re-run at 0.8) |
| Sample_1939 | 27 | heart | young | 0.5 | 14 | 20.0 | ok |
| Sample_1940 | 44 | heart | young | 0.5 | 17 | 21.6 | ok (has tiny bubble, n=11) |
| Sample_1941 | 9 | heart | young | 0.5 | 14 | 20.8 | ok |
| Sample_1943 | 75 | heart | old | 0.5 | 18 | 15.2 | ok |
| Sample_1945 | 39 | heart | young | 0.5 | 11 | 29.4 | ok |
| Sample_1946 | 71 | heart | old | 0.5 | 13 | 19.9 | ok |
| Sample_1950 | 40 | heart | young | 0.5 | 17 | 23.2 | ok (has tiny bubble, n=7) |
| Sample_3443 | 35 | brain | young | 0.5 | 10 | 30.9 | ok |
| Sample_3447 | 34 | brain | young | 0.5 | 13 | 28.2 | ok |
| Sample_3450 | 68 | brain | old | 0.5 | 12 | 32.2 | ok |
| Sample_3455 | 64 | brain | old | 0.5 | 14 | 34.8 | ok |
| Sample_3458 | 34 | brain | young | 0.5 | 12 | 22.8 | ok |
| Sample_3460 | 61 | brain | old | 0.5 | 11 | 39.3 | ok |

##### Re-runs
- Default resolution 0.5 (igraph Leiden, random_state=0) gave 10–18 bubbles for all samples.
- Sample_1936 had 46% of cells in one bubble at 0.5; re-ran at 0.8 (largest bubble 31%, 14 bubbles) and rebuilt the tree.
- Sample_1950 (7-cell bubble) and 1940 (11-cell bubble): tiny clusters stay the same at 0.2–1.0, so kept 0.5.
- Plots viewed: 1936 (before/after), 1950, 3460 (brain). Not all trees were viewed individually; sizes/bubble counts were checked in the table.

## 3. Cell types and young vs old DE

_Cell type composition, volcano plots, top genes per donor._ Folder: `analysis_results/de_markers_20261210_053159`

![fig3_celltype_composition](figures/de_markers_fig3_celltype_composition.png)

![fig4_volcano_cardiomyocytes](figures/de_markers_fig4_volcano_cardiomyocytes.png)

![fig4_volcano_endocardial_cells](figures/de_markers_fig4_volcano_endocardial_cells.png)

![fig4_volcano_fibroblasts](figures/de_markers_fig4_volcano_fibroblasts.png)

![fig4_volcano_lymphatic_cells](figures/de_markers_fig4_volcano_lymphatic_cells.png)

![fig4_volcano_macrophages](figures/de_markers_fig4_volcano_macrophages.png)

![fig4_volcano_mast_cells](figures/de_markers_fig4_volcano_mast_cells.png)

![fig4_volcano_neurons](figures/de_markers_fig4_volcano_neurons.png)

![fig4_volcano_pericytes](figures/de_markers_fig4_volcano_pericytes.png)

![fig4_volcano_smooth_muscle_cells](figures/de_markers_fig4_volcano_smooth_muscle_cells.png)

![fig4_volcano_t_cells](figures/de_markers_fig4_volcano_t_cells.png)

![fig5_genes_cardiomyocytes](figures/de_markers_fig5_genes_cardiomyocytes.png)

![fig5_genes_endocardial_cells](figures/de_markers_fig5_genes_endocardial_cells.png)

![fig5_genes_fibroblasts](figures/de_markers_fig5_genes_fibroblasts.png)

![fig5_genes_lymphatic_cells](figures/de_markers_fig5_genes_lymphatic_cells.png)

![fig5_genes_macrophages](figures/de_markers_fig5_genes_macrophages.png)

![fig5_genes_mast_cells](figures/de_markers_fig5_genes_mast_cells.png)

![fig5_genes_neurons](figures/de_markers_fig5_genes_neurons.png)

![fig5_genes_pericytes](figures/de_markers_fig5_genes_pericytes.png)

![fig5_genes_smooth_muscle_cells](figures/de_markers_fig5_genes_smooth_muscle_cells.png)

![fig5_genes_t_cells](figures/de_markers_fig5_genes_t_cells.png)

### Decision log (`de_markers_decision_log.md`)

#### DE markers decision log (heart only, pipeline run 20261210_052228)
Trees: run_dir `/app/analysis/bubbletree_20261210_053023` (13 heart samples, brain skipped). qc: qc_20261210_052247; bubbletree: bubbletree_20261210_053010.

##### Cell type labels
- Each bubble scored by marker sets (14 cell types from metadata) using the mean expression in the tree (`tree.expr`), z-scored over bubbles of the same tree; genes with mean expression < 0.05 were not allowed to count as positive (otherwise near-zero genes gave fake scores, e.g. adipocytes).
- Label = best score if >= 1.0 (b cells >= 1.5) and 0.3 ahead of the 2nd; else `unknown`. T and NK always scored together, so they are one `t cells` bubble (T/NK mixed, not split: 12 bubbles). Metadata "momocytes" read as monocytes. "endocardial cells" = the whole endothelial lineage (NPR3/SMOC1 plus VWF/PECAM1/PTPRB); I could not split vascular endothelium from endocardium.
- 184 bubbles: 32 unknown (11492 of 70724 cells); of these 23 flagged low-quality/ambient (below-median counts, no clear markers); 9 bubbles < 20 cells flagged. Several cardiomyocyte bubbles per donor are pooled.
- `obs['cell_type']` written into the heart processed files.

##### Design check
Heart young (<50) 5 donors: 3 healthy (1940, 1945, 1950), 1939 diabetes (27), 1941 DCM (9). Old 8: 3 healthy (1931, 1943, 1946), 3 diabetes, 1 DCM, 1 DCM+diabetes. Disease is mixed into the old group (5/8) and the age-9 donor is far from all others. Sex: 1945/1943/1946 female, others mixed (XIST shows up as an age hit in lymphatic cells: sex, not age).

##### Comparisons (donors young / old)
| cell type | all donors | healthy only | padj<0.05 all | padj<0.05 healthy |
|---|---|---|---|---|
| cardiomyocytes | 5 / 8 | 3 / 3 | 3 | 10 |
| endocardial cells | 5 / 8 | 3 / 3 | 0 | 2 |
| fibroblasts | 5 / 8 | 3 / 3 | 0 | 21 |
| lymphatic cells | 3 / 5 | not run (<2 per group) | 0 | - |
| macrophages | 5 / 8 | 3 / 3 | 1 | 19 |
| mast cells | 3 / 4 | not run (<2 per group) | 1 | - |
| neurons | 5 / 5 | 3 / 3 | 0 | 0 |
| pericytes | 5 / 8 | 3 / 3 | 0 | 13 |
| smooth muscle cells | 4 / 6 | 3 / 3 | 0 | 5 |
| t cells | 5 / 6 | 3 / 3 | 0 | 0 |

Skipped: adipocytes (1 young donor), monocytes (1/1 donors with >=20 cells), unknown bubbles. Dropped sample x cell type with < 20 cells: 8 (1933 t cells/lymphatic/neurons, 1935 neurons, 1940 monocytes/lymphatic, 1943 mast cells, 1950 mast cells). Healthy-only was not run for lymphatic and mast cells (only 1 healthy donor in a group).

##### Method
PyDESeq2 `~age_group`, contrast old vs young, on summed raw counts per donor x cell type; genes with < 10 total counts dropped; healthy model fitted separately on 3 vs 3 donors. BH padj from PyDESeq2. No fall-back test.
Marker list (`age_markers.csv`) = per gene and direction: padj < 0.05 in any model/cell type, OR nominal p < 0.05 with |log2FC| >= 0.5 in both the all-donor and healthy model in >= 1 cell type (>= 2 cell types, or a known senescence/SASP/stress/metabolism/proteostasis gene). Checked: Spearman of log2 CPM vs age (all / healthy donors) in the best cell type, leave-one-donor-out sign, possible cardiomyocyte ambient RNA (ACTC1, MB, TNNC1... in non-cardiomyocytes). `robust_for_GRN` = holds in healthy-only, >= 2 cell types, age trend agrees, leave-one-out stable, not ambient. Most of these hits are nominal only (3-vs-3 donors, little power).

##### Marker counts
| direction | category | n genes | robust | examples |
|---|---|---|---|---|
| down | inflammation/SASP | 5 | 1 | SOCS2, NFKBIA, CSF3R, TNFRSF11A |
| down | metabolism/OXPHOS | 5 | 0 | ACADVL, MT-CO2, MT-CYB, MT-ND3 |
| down | other | 30 | 10 | PER3, AFF3, CCDC144A, RANBP17 |
| down | proteostasis | 2 | 0 | CRYAB, FKBP4 |
| up | inflammation/SASP | 6 | 1 | AREG, PLA2G2A, TNFAIP8, IL6R |
| up | metabolism/OXPHOS | 3 | 1 | ALDH2, ETFB, NDUFA1 |
| up | other | 46 | 19 | FAM107B, ABCA6, PRUNE2, PCAT1 |
| up | proteostasis | 1 | 0 | FBXO32 |
| up | senescence | 2 | 0 | IGFBP5, CDKN2B |
| up | stress/dysfunction | 9 | 4 | NR4A3, NR4A1, NR4A2, NUPR1 |

Known genes: CDKN1A up with age only in healthy-only fibroblasts/cardiomyocytes (p 0.01-0.03), not in all donors; CDKN2A up (log2FC 1.5-2.2) but p > 0.09; IL6/CXCL8 not significant. B2M and HLA-A/B are not in the data (not in the processed gene list); HLA-DRB5 goes down. OXPHOS: MT-CO2/CYB/ND4L down in healthy fibroblasts only. No clear down-with-age proteostasis signal; CRYAB is up (and is a cardiomyocyte ambient gene).

##### What I re-ran
- First labelling scored on raw z-scores; adipocyte and b-cell labels came from near-zero genes, so I added the expression floor and a higher b-cell cut. Cardiomyocyte genes in other cell types (ACTC1, MB, TNNC1, CRYAB) are likely ambient and are flagged, not counted as robust. Regex categories were checked by hand (e.g. CDKN3, ACTC1, COL4A1 set to `other`).
- Figures viewed: fig3, fig5 cardiomyocytes and lymphatic, fig4 fibroblasts; the others were drawn but not all viewed.

## 4. Gene regulatory networks (SCENIC)

_Hub TF regulon activity vs age._ Folder: `analysis_results/grn_20261210_053940`

![fig6_regulon_heatmap](figures/grn_fig6_regulon_heatmap.png)

### Decision log (`grn_decision_log.md`)

#### GRN (pySCENIC) decision log, heart only (pipeline run 20261210_052228)

**Inputs:** de_markers folder `analysis_results/de_markers_20261210_053159` (109 candidate age markers, mostly nominal only; the log was read). Age groups from `bubbletree_20261210_053010/age_groups.csv` (young <50, old >=50). Brain skipped. Healthy = disease_status `normal` (3 young, 3 old).

##### Cell types
Run: cardiomyocytes, fibroblasts, endocardial cells, macrophages, pericytes (>=5 young and >=8 old donors with >=20 cells, and age markers).
Skipped: smooth muscle cells (1,314 cells, donors mostly <90 cells, cap would be <200), t cells (4 markers, tiny donors), neurons (478 cells, donors ~20-100), lymphatic and mast cells (no healthy comparison, no markers listed), adipocytes, monocytes (1 donor per group), unknown.

##### Matrices (log-normalized X, gene symbols, ENSG-only symbols dropped, duplicate symbols summed)
Gene filter: expressed in >=10% of cells, TFs kept at >=5%, all age markers kept. A gene absent from one donor's processed file counts as 0 for that donor. Cap per donor = lower quartile of donor cell counts (min 200), random with seed 0.
| cell type | cells x genes | cap/donor | largest/smallest donor | regulons (>=10 targets) | GRNBoost2 + cisTarget time |
|---|---|---|---|---|---|
| cardiomyocytes | 6309 x 5718 | 542 | 2.8 | 192 (144) | 901 s |
| fibroblasts | 8888 x 4324 | 717 | 1.4 | 173 (125) | 652 s |
| endocardial cells | 2382 x 4602 | 200 | 3.6 | 203 (162) | 528 s |
| macrophages | 5902 x 4115 | 482 | 1.8 | 166 (129) | 587 s |
| pericytes | 2399 x 2989 | 200 | 1.9 | 160 (133) | 395 s |

##### Seeds / stability
GRNBoost2 seed 0 for all. Fibroblasts re-run with seed 1 (`fibroblasts_seed1`, 166 regulons): 105 of 125 (>=10 targets) seed-0 regulons are found again (137 in seed 1); median Jaccard of shared targets 0.33; the regulon-age Spearman rho agrees between seeds (r = 0.80). FOS, ATF3, FOSL2, EGR1, MEIS1, CREM, TCF21, EBF1 regulons found in both. Only fibroblasts checked.

##### Analysis
Regulons >=10 targets; AUCell averaged per donor x cell type; Welch t-test old vs young and Spearman vs age, all donors (5/8) and healthy only (3/3); BH within cell type (columns `*_padj_*`). Overlap: Fisher (greater) of targets vs that cell type's age markers (up+down, markers listed for that cell type in age_markers.csv), universe = genes in the matrix; BH across regulons.
Hub rule (mine): (>=2 markers and nominal overlap p<0.05) OR (regulon in top 10% by size in the cell type and >=2 markers). `hub_reason` says which. 28 hub rows. Many are just large regulons; use `padj_overlap` to rank.

##### Checks / re-runs
- The first pericyte run was killed by my own interrupt (SIGINT); re-launched with a detached process, adjacency was reused (no change in results).
- Known TFs found: MEF2C, HAND2, SRF (cardiomyocytes; GATA4 not expressed enough, TBX5/NKX2-5 had no regulon of >=10 targets), ERG/FLI1/ETS1/GATA2 (endocardial), TCF21/EBF1 (fibroblasts), SPI1/CEBPB/IRF8 (macrophages). So the networks look sensible.
- Donor-level plots viewed (`output/grn_top_regulons_donors.png`). Leave-one-donor-out and without the age-9 donor checked for top hits.

## 5. Pseudotime (Palantir)

_Donor mean pseudotime vs age (descriptive)._ Folder: `analysis_results/pseudotime_20261210_064852`

![fig7_pseudotime_by_age](figures/pseudotime_fig7_pseudotime_by_age.png)

### Decision log (`pseudotime_decision_log.md`)

#### Pseudotime decision log (heart only, pipeline run 20261210_052228)

**Folders used:** grn `analysis_results/grn_20261210_053940` (has hub_tfs.csv; log read); de_markers `analysis_results/de_markers_20261210_053159` = the folder the GRN log names (matches; log read: no gene passed FDR in most cell types, markers are exploratory candidates); bubbletree `bubbletree_20261210_053010` (age_groups.csv); qc `qc_20261210_052247`.
**Split:** young <50 / old >=50 (same as GRN). **Heart only**, brain skipped. All 13 heart donors are one study, 10x 5' v1, so no chemistry/study batch inside heart. No donor batch correction was done.
**Excluded:** Sample_1941 (age 9, DCM): 18 years below the next donor (27), would sit alone at the young end and define the axis. Others are adults 27-75 and kept. GRN did include 1941, so the young group here is 4 donors (3 healthy: 1940, 1945, 1950), old 8 (3 healthy: 1931, 1943, 1946).
**Root donor:** Sample_1939, age 27, disease = diabetes (not healthy). The root is therefore a diseased donor and, by design, the youngest. `--root-sample Sample_1939`, seed 0.
**Mapping GRN tag -> obs['cell_type']:** cardiomyocytes, fibroblasts, endocardial_cells -> "endocardial cells", macrophages, pericytes (the 5 `regulons_<tag>.csv`; fibroblasts_seed1 is a re-run). All 5 run (>=3 healthy donors per age group, all donors >=20 cells, root donor has cells). Skipped: every other cell type (not in GRN). `obs['cell_type_flag']` does not exist in the processed files, so I removed `unknown` only (flagged bubbles were all `unknown` per the de_markers log).
**Cells:** cap per donor = GRN rule (lower quartile of donor counts, min 200), numpy default_rng(0), same draw order as GRN (1941 drawn then dropped), so every pooled cell has an AUCell row. Cardiomyocytes 5767 cells, cap 542, largest/smallest donor 2.8; fibroblasts 8171, 717, 1.4; endocardial 2182, 200, 3.6; macrophages 5495, 482, 1.8; pericytes 2199, 200, 1.9.
**Space:** X is log-normalized (not re-normalized). Sex genes removed (XIST, TSIX, chrY; 27 genes). Genes in >=20 cells; 2000 HVGs (seurat) on the pooled cells, no age markers added; 43-58 of 109 age markers are in the HVG set anyway. New PCA (scaled HVGs): PCs 14 / 18 / 13 / 17 / 8 (cardio / fibro / endo / macro / pericytes; rule: PCs with variance > 1.5x the mean of PCs 41-50, min 8). Multiscale diffusion components (runner): 8 / 6 / 8 / 4 / 2. Palantir seed 0, 10 diffusion comps, knn 30, root = cell of 1939 nearest its multiscale centroid. No reversal or reorientation: `pseudotime_age` = raw Palantir value.
**Donor separation (median share of 30 nearest neighbors from the same donor; ~0.09 if mixed):** cardiomyocytes 0.90 (cells cluster almost purely by donor), fibroblasts 0.80, macrophages 0.55, endocardial 0.48, pericytes 0.34. Cardiomyocyte and fibroblast pseudotime mainly orders donors. In cardiomyocytes the root donor 1939 alone sits at ~0.15 and every other donor at 0.57-0.80.
**Root stability / methods:** alt-root Spearman: cardio 0.53,1,1,1; fibro 1,1,1,1; endo 1,0.52,1,0.52; macro 1,1,1,-0.58 (unstable); pericytes 1,1,1,1. Palantir vs DPT: 0.88 / 0.26 / 0.76 / 0.66 / -0.04. Pericytes (2 multiscale comps) and fibroblasts (DPT 0.26) are not well defined axes. Pseudotime vs total_counts: 0.32 / -0.17 / 0.10 / -0.01 / 0.26; vs pct mito: 0.04 / 0.04 / 0.08 / -0.15 / 0.16.
**Age tests (donor mean pseudotime; Spearman, permutation p; 12 donors = 100k permutations, 6 healthy = exact):** no cell type shows an age trend (table in pseudotime_age_tests.csv). All: rho 0.34 / -0.24 / -0.29 / 0.01 / 0.06 (p 0.27-0.99). Healthy: 0.26 / -0.43 / -0.66 / -0.31 / 0.26 (p 0.17-0.66). Leave-one-out ranges overlap zero or flip sign; Mann-Whitney young vs old p >= 0.1. All genes/regulons/hub TFs are labelled "axis does not follow age".
**Genes/regulons:** within-donor Spearman vs pseudotime (HVG + 109 age markers; regulons >=10 targets, AUCell matched to all pooled cells, see aucell_cells_matched_per_donor.csv); "consistent" = same sign in >=75% of donors; sign-test p across donors. No MAGIC.
**Not applicable:** no reprogramming (Yamanaka) data in this dataset; not searched.
**Re-runs:** none to tune the axis. Initial pooling code was fixed because processed files have different gene sets per donor (union with zeros, as in GRN).
**Uncertain:** young group has one diseased root donor; age is confounded with disease (5/8 old donors diseased); 3 vs 3 healthy donors give little power.

## 6. In silico TF perturbation (CellOracle)

_Hub TFs vs random TFs._ Folder: `analysis_results/perturbation_20261210_065524`

![fig8_null_cardiomyocytes](figures/perturbation_fig8_null_cardiomyocytes.png)

![fig8_null_endocardial_cells](figures/perturbation_fig8_null_endocardial_cells.png)

![fig8_null_fibroblasts](figures/perturbation_fig8_null_fibroblasts.png)

![fig8_null_macrophages](figures/perturbation_fig8_null_macrophages.png)

![fig8_null_pericytes](figures/perturbation_fig8_null_pericytes.png)

### Decision log (`perturbation_decision_log.md`)

#### Perturbation (CellOracle) decision log, heart only, pipeline run 20261210_052228

**Inputs:** pseudotime `analysis_results/pseudotime_20261210_064852` (decision log read; excluded `Sample_1941` passed via `--exclude-samples`); GRN `analysis_results/grn_20261210_053940` (`hub_tfs.csv`, `regulons_<tag>.csv`; decision log read). Inputs not modified. Output: `analysis_results/perturbation_20261210_065524`.
**Age groups:** young/old exactly as stored in the pseudotime h5ad (young <50, old >=50). 4 young and 8 old donors (3 healthy young, 3 healthy old). Not reassigned; pseudotime root (Sample_1939) untouched. Palantir coordinate not used as an aging score.
**CellOracle:** version 0.18.0 (`.venv-celloracle`, Python 3.10). Base GRN: built-in human promoter base GRN `hg19_gimmemotifsv5_fpr2` (hg19, not cell-type specific, no ATAC).
**Settings (fixed runner, not changed):** `--gene-set hubs_targets` (HVGs + hub TFs + regulon targets, rebuilt from processed h5ad; HVG count check r=1.0000 for every type), 50 PCs, KNN k=30, bagging ridge alpha=10, 20 bags, 3 propagation steps, `--n-null 100`, null seed 0, 8 jobs. Scores: donor-equal-weighted, all donors and healthy donors.
**Primary test:** pre-specified mode (KO if up_with_age, OE if down_with_age). KO and OE are near mirror images (ko_oe_effect_correlation -0.95 to -1.0), so each TF counts once.

| cell type | genes in model | hub TFs | simulated | skipped | null TFs |
|---|---|---|---|---|---|
| cardiomyocytes | 2012 | 2 | 2 | none | 94 (only 94 eligible) |
| endocardial cells | 2047 | 1 | 1 | none | 100 |
| fibroblasts | 3190 | 19 | 17 | CHD1, ZNF704: absent from base GRN | 100 |
| macrophages | 2182 | 2 | 2 | none | 100 |
| pericytes | 2088 | 4 | 4 | none | 100 |

No cell type was skipped by the pseudotime stage among the 5 GRN cell types; every run exited with code 0. No failures. (Cell types not in the GRN/pseudotime stage were not run.) Logs: `celloracle_<tag>.log`.

##### Results (exploratory; pre-specified mode, cosine = reversal direction score, percentile/p vs random non-hub TFs)
Smallest within-type BH: 0.021 (cardiomyocyte ATF3); across all types 0.129 (all donors) and 0.274 (healthy).
- Cardiomyocytes: ATF3 KO cos 0.42, pct 100, p 0.011 (healthy 0.53, pct 98.9, p 0.021); JUND KO 0.35, pct 97.9, p 0.032 (healthy 0.32, pct 92.6, p 0.084). Both positive in both scorings. But cardiomyocyte pseudotime mostly separates donors and neither hub holds in healthy donors (holds_healthy_only False).
- Fibroblasts: all-donor nominal p<0.05 for XBP1 OE (0.28), FOS KO, RUNX2 KO, EGR1 KO, ATF3 KO (cos 0.11-0.16), but none in healthy-only scoring (cos about 0, percentiles 5-47; sign flips for XBP1, FOS, EGR1, ATF3). FOSL2 KO is the opposite: negative all-donor (pct 7), healthy-only p 0.02. Within-type BH >= 0.135 for all. Not consistent.
- Macrophages: ETV6 OE all-donor p 0.04 (cos 0.27) but healthy cos -0.22 (pct 8); MAF KO p 0.09, healthy negative.
- Endocardial: ETS1 OE all-donor p 0.07, healthy cos -0.39 (pct 0).
- Pericytes: GLIS3, FOSL2, NFIA KO and ZBTB16 OE all p >= 0.12; small positive all/healthy for the three KOs. Nothing distinguishable from random.

##### Limitations
- Small donor numbers (12 donors, 3 vs 3 healthy), weak age signal; pseudotime showed no age trend, and no hub TF's activity change holds in healthy donors only. Age is confounded with disease; the healthy-only score still uses a network fitted on all donors.
- Hubs were selected for age-associated regulons and their targets added to the gene space, so beating random TFs partly reflects selection. Null TFs are not matched for expression or out-degree. Empirical p only compares with random TFs in the same model (min ~0.01); ~26 hubs tested, so a few nominal p<0.05 are expected by chance. Cardiomyocyte null has 94 TFs.
- Base GRN is generic hg19 promoter motifs, not heart-specific. Linear model, KO and OE mirror each other; no feedback, protein or signaling effects. Predictions are not experimental perturbations and are not evidence that any TF rejuvenates cells. No scGPT/GEARS/validation run.
- Summary-script plotting emitted only matplotlib deprecation warnings.

## 7. In silico TF perturbation (scGPT foundation model)

_The same hub TFs scored with scGPT, against CellOracle (optional stage)._ Folder: `analysis_results/scgpt_20261210_072842`

![fig8b_scgpt_vs_celloracle](figures/scgpt_fig8b_scgpt_vs_celloracle.png)

### Decision log (`scgpt_decision_log.md`)

#### scGPT perturbation decision log (script stage, no agent)

Zero-shot in silico perturbation with the pretrained scGPT whole-human model (`src/06_perturbation/run_scgpt.py`): the same hub TFs, pre-specified modes and random-TF null as CellOracle, scored in scGPT's cell-embedding space instead of gene space.

##### Settings
- Model: `/app/data/scgpt/whole_human`; tokens per cell 1200 (top expressed genes, no random sampling); binning ties sent to the middle bin (deterministic).
- Cells per donor (max): 100; random null TFs requested: 100; seed 0.
- Score: cosine between the mean embedding shift of old cells (donor means first) and young - old, on all donors and on healthy donors; empirical p against the random TFs in the same mode.

##### Cell types
| cell type | device | donors (young/old) | cells | hubs simulated | null TFs | seconds | note |
|---|---|---|---|---|---|---|---|
| cardiomyocytes | cuda (NVIDIA GeForce RTX 5090) | 4/8 | 1200 | 2 of 2 | 100 | 260 |  |
| endocardial cells | cuda (NVIDIA GeForce RTX 5090) | 4/8 | 1156 | 1 of 1 | 100 | 248 |  |
| fibroblasts | cuda (NVIDIA GeForce RTX 5090) | 4/8 | 1200 | 19 of 19 | 100 | 270 |  |
| macrophages | cuda (NVIDIA GeForce RTX 5090) | 4/8 | 1200 | 2 of 2 | 100 | 236 |  |
| pericytes | cuda (NVIDIA GeForce RTX 5090) | 4/8 | 1200 | 4 of 4 | 100 | 207 |  |

##### Results (exploratory)
- 28 hub pairs scored; all-donor p<0.05: 5; p<0.10 in both scorings: 0; BH q<0.05 across all hubs: 0.
- Compared with CellOracle (`/app/analysis_results/perturbation_20261210_065524`): 26 hubs scored by both; Spearman rho of null percentiles 0.02; same cosine sign 13/26; p<0.10 in both scorings in both models: 0.

| cell type | TF | mode | scGPT p all / healthy | CellOracle p all / healthy |
|---|---|---|---|---|
| cardiomyocytes | JUND | knockout | 0.119 / 0.092 | 0.032 / 0.084 |
| cardiomyocytes | ATF3 | knockout | 0.317 / 0.034 | 0.011 / 0.021 |

##### Limitations
- Zero-shot: scGPT was not fine-tuned on any perturbation data, and removing or raising one gene among ~1,200 input genes moves the embedding only a little. Benchmarks report that foundation models do not beat simple baselines at predicting perturbation effects, so this is a second, differently built model view, not stronger evidence.
- The score lives in embedding space, not gene space; it cannot say which genes would change.
- Knockout only changes cells whose input contains the TF (`frac_old_cells_with_tf`); null TFs are not matched on expression.
- Same donors, hubs and selection as CellOracle, so agreement between the two models is consistency under the same selection, not independent replication.

## 8. Candidate prioritization

_From hub TFs to bench candidates._ Folder: `analysis_results/validation_20261210_074912`

![fig9_candidates](figures/validation_fig9_candidates.png)

See [validation_plan.md](validation_plan.md).

### Decision log (`validation_decision_log.md`)

#### Validation decision log (Step 5, proposal only), pipeline run 20261210_052228

**Perturbation run used (read only, not modified):** `analysis_results/perturbation_20261210_065524`. Its decision log was read first.
**scGPT folder used:** `analysis_results/scgpt_20261210_072842` (decision log read). scGPT agrees (both scGPT p<0.10, `scgpt_near`) with **0 of 2** shortlisted candidates. ATF3: scGPT p 0.317 all / 0.034 healthy. JUND: p 0.119 / 0.092. scGPT does not change the shortlist; it shares hubs, donors and selection with CellOracle, so any agreement is consistency, not replication.
**Output folder:** `analysis_results/validation_20261210_074912`. No simulation, scoring or wet-lab work was done here. Processed h5ad files not used.

##### Thresholds (script defaults, unchanged)
Alpha 0.05, near-miss 0.10 on the empirical p in both scorings; BH <0.05 in both scorings for `passes_bh`. Pre-specified mode only, one row per cell type x TF.

##### Shortlist
28 hub pairs; 26 simulated (CHD1 and ZNF704 absent from base GRN); **2 shortlisted**: cardiomyocyte ATF3 KO (beats null in both scorings, p 0.011/0.021) and cardiomyocyte JUND KO (near miss, p 0.032/0.084). **0 pass BH** (smallest all-donor q 0.129, healthy 0.274). Both are knockouts (loss of function). No other cell type has a candidate; fibroblast signals (XBP1, FOS, EGR1, ATF3, RUNX2) are all-donor only and not seen in healthy-only scoring.

##### Figure
Dot grid `fig9_candidates.png` (28 hub pairs, at most 32), drawn with `rf.fig_candidate_grid` and viewed.

##### Stress-gene flag
Shortlisted: **ATF3 and JUND** (both flagged, discussed in the plan). Flagged but not shortlisted: pericyte FOSL2, fibroblast NFIL3, ATF3, FOS, FOSL2, EGR1. Age signal in these may be a tissue-handling artifact.

##### DGIdb
Endpoint `https://dgidb.org/api/graphql`, queried 2026-12-10, cache `analysis_results/validation_cache/dgidb_cache.json`. The query succeeded.
| gene | interactions | approved drugs |
|---|---|---|
| ATF3 | 2 | 2 (progesterone, trofinetide) |
| JUND | 1 | 1 (clozapine) |
None has a stated directionality or interaction type, so none is a documented inhibitor; no drug is proposed. Genetic tools (CRISPRi/RNAi) are suggested instead (my reasoning, not a drug record). Categories: both "transcription factor"; JUND also tumour suppressor / TF complex (GO).

##### Limitations carried over
- 12 donors (4 young, 8 old; 3 vs 3 healthy), weak age signal, no age trend in pseudotime; age confounded with disease. Neither shortlisted hub holds in healthy donors alone (`holds_healthy_only` False); cardiomyocyte pseudotime mostly separates donors.
- Hubs were selected for age-associated regulons; null TFs not matched on expression or out-degree; empirical p minimum about 0.01 (cardiomyocyte null has 94 TFs); about 26 hubs tested, so nominal p<0.05 is expected by chance.
- Generic hg19 promoter base GRN, linear model, KO and OE mirror each other, no feedback or protein effects. All-donor and healthy-only scores come from one network fitted on all donors.
- scGPT is zero-shot, embedding-space only, and uncorrelated with CellOracle across hubs (Spearman 0.02).
- Clock and cell-model suggestions are my own reasoning; I could not confirm clock validation in cardiomyocytes.
All candidates are hypotheses for a laboratory to test; none is validated.
