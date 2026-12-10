# Human cellular aging: pipeline report

Run `20261209_021453`, built 2026-12-09 06:30. Every result here is exploratory: few donors, age overlaps with disease, and see each stage's log for what passed multiple-testing correction.

| Stage | Results folder | Source |
|---|---|---|
| qc | `analysis_results/qc_20261209_021504` | run |
| bubbletree | `analysis_results/bubbletree_20261209_022252` | run |
| de_markers | `analysis_results/de_markers_20261209_022513` | run |
| grn | `analysis_results/grn_20261209_022950` | run |
| pseudotime | `analysis_results/pseudotime_20261209_054555` | run |
| perturbation | `analysis_results/perturbation_20261209_055540` | run |
| validation | `analysis_results/validation_20261209_062818` | run |

## 1. QC and normalization

_Cells kept per sample._ Folder: `analysis_results/qc_20261209_021504`

![fig2_qc_cells](figures/qc_fig2_qc_cells.png)

### Decision log (`qc_decision_log.md`)

#### QC decision log

| sample | age | tissue | format | cells before | cells after | doublets removed | genes kept | thresholds | PCs (neighbors) | status |
|---|---|---|---|---|---|---|---|---|---|---|
| 1931 | 68 | heart | 10x 5' v1 | 8763 | 8745 | 18 | 16288 | min_genes=0;max_mt=100%;min_cells_gene=3;cells pre-filtered; no cell filter | 15 (30) | ok |
| 1932 | 58 | heart | 10x 5' v1 | 5431 | 5413 | 18 | 16617 | min_genes=0;max_mt=100%;min_cells_gene=3;cells pre-filtered; no cell filter | 15 (30) | ok |
| 1933 | 53 | heart | 10x 5' v1 | 1744 | 1741 | 3 | 14868 | min_genes=0;max_mt=100%;min_cells_gene=3;cells pre-filtered; no cell filter | 15 (15) | ok |
| 1934 | 62 | heart | 10x 5' v1 | 3849 | 3847 | 2 | 15685 | min_genes=0;max_mt=100%;min_cells_gene=3;cells pre-filtered; no cell filter | 15 (15) | ok |
| 1935 | 61 | heart | 10x 5' v1 | 2798 | 2797 | 1 | 15156 | min_genes=0;max_mt=100%;min_cells_gene=3;cells pre-filtered; no cell filter | 15 (15) | ok |
| 1936 | 60 | heart | 10x 5' v1 | 3965 | 3960 | 5 | 15449 | min_genes=0;max_mt=100%;min_cells_gene=3;cells pre-filtered; no cell filter | 15 (15) | ok |
| 1939 | 27 | heart | 10x 5' v1 | 11813 | 11794 | 19 | 16751 | min_genes=0;max_mt=100%;min_cells_gene=3;cells pre-filtered; no cell filter | 15 (30) | ok |
| 1940 | 44 | heart | 10x 5' v1 | 3967 | 3965 | 2 | 15651 | min_genes=0;max_mt=100%;min_cells_gene=3;cells pre-filtered; no cell filter | 15 (15) | ok |
| 1941 | 9 | heart | 10x 5' v1 | 5337 | 5334 | 3 | 16339 | min_genes=0;max_mt=100%;min_cells_gene=3;cells pre-filtered; no cell filter | 15 (30) | ok |
| 1943 | 75 | heart | 10x 5' v1 | 5535 | 5530 | 5 | 16449 | min_genes=0;max_mt=100%;min_cells_gene=3;cells pre-filtered; no cell filter | 19 (30) | ok |
| 1945 | 39 | heart | 10x 5' v1 | 5899 | 5895 | 4 | 15955 | min_genes=0;max_mt=100%;min_cells_gene=3;cells pre-filtered; no cell filter | 15 (30) | ok |
| 1946 | 71 | heart | 10x 5' v1 | 8869 | 8859 | 10 | 16595 | min_genes=0;max_mt=100%;min_cells_gene=3;cells pre-filtered; no cell filter | 15 (30) | ok |
| 1950 | 40 | heart | 10x 5' v1 | 2899 | 2895 | 4 | 15417 | min_genes=0;max_mt=100%;min_cells_gene=3;cells pre-filtered; no cell filter | 18 (15) | ok |
| 3443 | 35 | brain | 10x 3' v2 | 24241 | 5877 | 2 | 22283 | min_genes=300;max_mt=10%;min_cells_gene=3 | 15 (30) | ok |
| 3444 | 50 | brain | 10x 3' v2 | 6618 | 2289 | 10 | 21587 | min_genes=300;max_mt=10%;min_cells_gene=3 | 15 (15) | ok |
| 3447 | 34 | brain | 10x 3' v2 | 80129 | 6877 | 1 | 23530 | min_genes=400;max_mt=10%;min_cells_gene=3 | 15 (30) | ok |
| 3450 | 68 | brain | 10x 3' v2 | 74513 | 3838 | 78 | 23939 | min_genes=300;max_mt=10%;min_cells_gene=3 | 15 (15) | ok |
| 3455 | 64 | brain | 10x 3' v2 | 35988 | 5446 | 132 | 22822 | min_genes=300;max_mt=10%;min_cells_gene=3 | 15 (30) | ok |
| 3458 | 34 | brain | 10x 3' v2 | 24185 | 3745 | 27 | 23848 | min_genes=300;max_mt=10%;min_cells_gene=3 | 15 (15) | ok |
| 3460 | 61 | brain | 10x 3' v2 | 47755 | 3963 | 1 | 20740 | min_genes=300;max_mt=10%;min_cells_gene=3 | 15 (15) | ok |

##### Skipped steps
- Heart (13 samples): raw integer counts but already cell-filtered upstream (every cell has >=~900 UMIs, >=~400 genes, mito <~5%). No cell filter applied. Gene filter (>=3 cells) still applied. All X were integer counts, none normalized/scaled, so all were normalized once by me.
- Brain (7 samples): unfiltered, dominated by empty droplets / ambient RNA (~100 UMIs). Filtered on genes per cell >=300 (3447: >=400, because its ambient peak is broader) and mito <10%, chosen at the valley after the empty-droplet peak. No max genes/counts cut; Scrublet handles doublets.

##### Method
- Scrublet (`sc.pp.scrublet`, random_state=0) on raw counts after cell filter, for all samples including pre-filtered heart. Doublet rates were 0-2.4% (<20%), so all predicted doublets were removed. Rates are low; Scrublet's automatic threshold may be conservative.
- Normalize to 1e4 + log1p; `layers['counts']` holds raw counts; X is log-normalized over all genes. 2000 HVG (seurat), PCA (50 comps, masked to HVG, random_state=0), neighbors, UMAP (random_state=0).
- PCs: elbow of log variance ratio (furthest point from the PC1-PC50 chord), minimum 15, max 40. Neighbors 15 if <5000 cells else 30.

##### Re-runs
- Samples 1931 and 3444 were first run with a minimum of 10 PCs; the elbow was very sharp, so I raised the minimum to 15 to keep weaker structure and reran them and all others with the final setting.
- fig_qc_cells needs no `age` column in the summary (it merges age from donors), so I passed the summary without `age`; the CSV on disk keeps it.

## 2. Clustering and young/old grouping

_Heart donors by age and disease, with the young/old split._ Folder: `analysis_results/bubbletree_20261209_022252`

![fig1_donors](figures/bubbletree_fig1_donors.png)

### Decision log (`bubbletree_decision_log.md`)

#### Bubbletree decision log

Inputs: qc folder `analysis_results/qc_20261209_021504` (all 20 samples status ok). Trees: `/app/analysis/bubbletree_20261209_022345` (60 files, 20 trees).

##### Age grouping
- young = age < 55 (n=10), old = age >= 55 (n=10). 55 is the median age (55.5), so the groups are balanced. Ages: young 9-53, old 58-75. Donors at 50 and 53 are close to the line, so the split there is a judgement call.
- Heart: young 6 (3 healthy, 3 diseased), old 7 (3 healthy, 4 diseased). Disease is spread over both groups.
- Brain: young 4 (3 multiple sclerosis, 1 healthy), old 3 (all healthy). Age and disease are almost completely mixed up in brain. Tissue is also a separate factor, since brain and heart differ in chemistry and cell types.
- Each tree is one donor, so `age_group` is the same in every bubble of a tree. Grouping is in `age_groups.csv` and matches `obs['age_group']`.

##### Clustering
Leiden (igraph, random_state=0) on the existing graph. Per sample I picked the lowest resolution from 0.2, 0.4, 0.6, 0.8, 1.0, 1.2 that gave 10-16 bubbles and a largest bubble of at most 25% of cells (fallback 0.8). I did this to keep the trees readable.

| sample | age | tissue | disease | age group | resolution | bubbles | largest bubble share | status |
|---|---|---|---|---|---|---|---|---|
| Sample_1931 | 68 | heart | normal | old | 0.8 | 13 | 21% | ok |
| Sample_1932 | 58 | heart | dilated cardiomyopathy | old | 0.6 | 14 | 18% | ok |
| Sample_1933 | 53 | heart | diabetes | young | 0.6 | 11 | 21% | ok |
| Sample_1934 | 62 | heart | diabetes | old | 0.4 | 10 | 24% | ok |
| Sample_1935 | 61 | heart | dilated cardiomyopathy, diabetes | old | 0.4 | 14 | 23% | ok |
| Sample_1936 | 60 | heart | diabetes | old | 0.4 | 10 | 24% | ok |
| Sample_1939 | 27 | heart | diabetes | young | 0.8 | 16 | 20% | ok |
| Sample_1940 | 44 | heart | normal | young | 0.2 | 11 | 22% | ok |
| Sample_1941 | 9 | heart | dilated cardiomyopathy | young | 0.6 | 12 | 15% | ok |
| Sample_1943 | 75 | heart | normal | old | 0.2 | 13 | 22% | ok |
| Sample_1945 | 39 | heart | normal | young | 0.8 | 12 | 22% | ok |
| Sample_1946 | 71 | heart | normal | old | 0.8 | 13 | 19% | ok |
| Sample_1950 | 40 | heart | normal | young | 0.8 | 17 | 15% | ok |
| Sample_3443 | 35 | brain | multiple sclerosis | young | 0.6 | 11 | 17% | ok |
| Sample_3444 | 50 | brain | multiple sclerosis | young | 0.8 | 14 | 20% | ok |
| Sample_3447 | 34 | brain | multiple sclerosis | young | 0.8 | 14 | 19% | ok |
| Sample_3450 | 68 | brain | healthy | old | 0.6 | 15 | 17% | ok |
| Sample_3455 | 64 | brain | healthy | old | 0.8 | 15 | 21% | ok |
| Sample_3458 | 34 | brain | healthy | young | 0.6 | 12 | 21% | ok |
| Sample_3460 | 61 | brain | healthy | old | 0.8 | 14 | 19% | ok |

##### Re-runs
- No tree was rebuilt after viewing. I looked at the trees for 1931 (heart) and 3444 (brain), and they looked fine. No sample had one dominant bubble (largest is at most 24%). The smallest bubbles are 14-30 cells (e.g. 1931 has one with 20), and I kept them.
- Before settling the rule I only tried the resolution grid on all samples (clustering only, nothing saved) to see bubble counts.

## 3. Cell types and young vs old DE

_Cell type composition, volcano plots, top genes per donor._ Folder: `analysis_results/de_markers_20261209_022513`

![fig3_celltype_composition](figures/de_markers_fig3_celltype_composition.png)

![fig4_volcano_cardiomyocytes](figures/de_markers_fig4_volcano_cardiomyocytes.png)

![fig4_volcano_endocardial_cells](figures/de_markers_fig4_volcano_endocardial_cells.png)

![fig4_volcano_endothelial_cells](figures/de_markers_fig4_volcano_endothelial_cells.png)

![fig4_volcano_fibroblasts](figures/de_markers_fig4_volcano_fibroblasts.png)

![fig4_volcano_macrophages](figures/de_markers_fig4_volcano_macrophages.png)

![fig4_volcano_pericytes](figures/de_markers_fig4_volcano_pericytes.png)

![fig5_genes_cardiomyocytes](figures/de_markers_fig5_genes_cardiomyocytes.png)

![fig5_genes_endocardial_cells](figures/de_markers_fig5_genes_endocardial_cells.png)

![fig5_genes_endothelial_cells](figures/de_markers_fig5_genes_endothelial_cells.png)

![fig5_genes_fibroblasts](figures/de_markers_fig5_genes_fibroblasts.png)

![fig5_genes_macrophages](figures/de_markers_fig5_genes_macrophages.png)

![fig5_genes_pericytes](figures/de_markers_fig5_genes_pericytes.png)

### Decision log (`de_markers_decision_log.md`)

#### DE markers decision log (heart only)

Trees: run_dir `/app/analysis/bubbletree_20261209_022345` (from the bubbletree log; 20 trees, 7 brain skipped -> 13 heart donors, none missing). Processed files now also carry `obs['cell_type']`.

##### Cell-type labels
- Each bubble scored on marker sets for the metadata cell types (z-scored mean of set genes across bubbles; set must be on in >=15% of cells). Best set wins; `unknown` if best z < 1. T and NK merged to `t/nk cells` (they cluster together). Checked with a TNNT2 tree plot (1931).
- 166 bubbles: 3 `unknown` (high counts, no markers; possible doublet/ambient), 23 flagged in total (20 with <30 cells, e.g. tiny `neurons` bubbles that are probably glia/Schwann, 4 macrophage bubbles mixed with monocytes, 1 cardiomyocyte mixed with adipocyte). No bubble re-clustered.

##### Comparisons (old vs young; young = <55, as in bubbletree stage)
- Pseudobulk = summed raw counts per sample x cell type. 3 sample x cell type dropped (<20 cells: 1933 neurons, 1935 neurons, 1950 mast cells).
- All donors (young/old): cardiomyocytes, endocardial, endothelial, fibroblasts, macrophages, pericytes 6/7; smooth muscle 4/3; t/nk 6/6; neurons 5/5; lymphatic 3/5; mast 3/3; monocytes 2/3.
- Healthy only (normal donors 39,40,44 vs 68,71,75): 3/3 for cardiomyocytes, endocardial, endothelial, fibroblasts, macrophages, pericytes, neurons, t/nk; smooth muscle 3/2.
- Skipped: adipocytes (no young donor), unknown; healthy-only for lymphatic (1/2), mast (2/1), monocytes (1/1).

##### Method
- PyDESeq2, `~age_group`, contrast old vs young, healthy-only as a separate fit. Genes kept: >=10 total counts and >0 in >=4 donors. BH padj.
- Candidates: p<0.01 (all donors) or padj<0.1 (either model), baseMean>=20. "Healthy holds" = same sign and p<0.05 in healthy-only. "Continuous ok" = same-sign Spearman |rho|>=0.5 of log CPM vs age, in all and in healthy donors. "Robust" (age_markers.csv) = healthy holds + continuous ok in >=2 cell types.
- Figure genes also had to keep their direction when any one donor was left out.

##### Re-runs / checks
- First label scoring (clipped z only) gave B-cell/neuron labels driven by one gene (e.g. CD79B in endothelium); re-did with the 15% expression rule.
- Excluded unmapped Ensembl IDs from the figure genes.
- Per-donor plots checked: COL25A1 (cardiomyocytes) is driven mostly by one donor (68), and CYP7B1 by the young diseased donor 27; treat as weak.

##### Caveats
- Very little power (3 vs 3 healthy donors): few padj<0.1 hits (0-30 per cell type). Most evidence is nominal.
- Healthy-only OXPHOS/mito genes go UP with age in many cell types (opposite to expectation); likely a technical or composition shift in 3 vs 3 donors, not a biological finding. No senescence/SASP gene (CDKN1A, CDKN2A, IL6, CXCL8) was a consistent hit.

## 4. Gene regulatory networks (SCENIC)

_Hub TF regulon activity vs age._ Folder: `analysis_results/grn_20261209_022950`

![fig6_regulon_heatmap](figures/grn_fig6_regulon_heatmap.png)

### Decision log (`grn_decision_log.md`)

#### GRN (pySCENIC) decision log - heart only

**Inputs:** de_markers `analysis_results/de_markers_20261209_022513` (age_markers.csv, 542 exploratory candidates; almost none pass FDR). Heart only, 13 donors (young <55: 6; old: 7; healthy/normal 39,40,44 vs 68,71,75).
**Run:** `analysis_results/grn_20261209_022950`.

##### Cell types
- Run (>=2 donors per age group with >=20 cells, and age markers): cardiomyocytes, endocardial cells, endothelial cells, fibroblasts, macrophages, pericytes, smooth muscle cells (4 young / 3 old donors; healthy 3 vs 2).
- Skipped: t/nk cells (only 3 markers, tiny donors), lymphatic, mast, monocytes, neurons (too few donors/cells for a healthy contrast, or few cells), adipocytes (no young donor), unknown.

##### Matrices, seeds, filters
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

##### Seed stability (cardiomyocytes, seed 0 vs 1, same matrix)
- Regulons: 143 vs 134, 102 shared by name (with >=10 targets: 115 vs 108, 81 shared). Median target-set Jaccard of shared regulons 0.23: TFs are reproducible, exact target lists only partly.
- Donor-mean activity of shared regulons correlates well (median r 0.85), but age rho is less stable (rho-vs-rho 0.63). NFIA rho -0.57 -> -0.28, FOSL2 0.49 -> 0.26 in seed 1; SP4 0.70 -> 0.64. Treat cardiomyocyte age effects as weak.

##### Tests
- Donor-level mean AUCell, regulons with >=10 targets. Welch t-test and Mann-Whitney (old vs young), Spearman vs age; all donors and healthy only; BH within cell type. **No regulon passes FDR<0.1** in any test; ~1-9 regulons per cell type have nominal p<0.05 (about what chance gives).
- Overlap: Fisher (greater) of regulon targets vs up+down age markers of that cell type, universe = genes in that cell type's matrix. Hub = >=3 markers in targets with Fisher p<0.05 (nominal, BH q is mostly >0.05), or top-10% target count with Spearman p<0.05. `holds_healthy` = same direction in healthy donors and |rho|>=0.5.
- Sanity: known TFs recovered (cardiomyocytes MEF2A/MEF2C/SRF/GATA6; endothelial/endocardial ERG, SOX17, FLI1; fibroblast TCF21, EBF1; macrophage SPI1, IRF8, RUNX1). GATA4/TBX5/NKX2-5 had no regulon in cardiomyocytes.

##### Re-runs / checks
- Added seed-1 re-run of cardiomyocytes (stability). No matrix was re-built. Leave-one-donor-out and drop-donor-1941 (age 9, DCM) Spearman checks added to hub_tfs.csv (`loo_same_sign`, `rho_no1941`).
- Donor plots viewed (output/grn_top_regulons_donor.png). Several fibroblast/pericyte effects are pulled by a few high old donors (1943, 1931, 1936).

##### Post-run fix (by hand, 2026-12-09)
`run_celloracle.py` needs `direction_activity`, `activity_change_all` and `holds_healthy_only`, which this run did not write. They were added to `hub_tfs.csv` from its own columns, with the definitions used by the 2026-12-06 GRN run: direction from the sign of `diff_old_minus_young_all`; `activity_change_all` = `t_p_all` or `spearman_p_all` < 0.05; `holds_healthy_only` = `activity_change_all`, same sign in healthy donors, and `t_p_healthy` or `spearman_p_healthy` < 0.05. The table as the agent wrote it is kept as `hub_tfs_as_written.csv`. No other value changed.

## 5. Pseudotime (Palantir)

_Donor mean pseudotime vs age (descriptive)._ Folder: `analysis_results/pseudotime_20261209_054555`

![fig7_pseudotime_by_age](figures/pseudotime_fig7_pseudotime_by_age.png)

### Decision log (`pseudotime_decision_log.md`)

#### Pseudotime decision log (heart only, age-anchored coordinate for perturbation)

**Inputs.** GRN `analysis_results/grn_20261209_022950` (has hub_tfs.csv). Age markers: `analysis_results/de_markers_20261209_022513` = the folder named in the GRN log (same one). Its log says no gene passed FDR robustly, so the markers are exploratory. Output: `analysis_results/pseudotime_20261209_054555`. Brain skipped.
**Split.** Same as GRN: young <55, old >=55. Sample_1941 (age 9, DCM) excluded from everything. 12 donors: young 1939(27, diabetes), 1945, 1950, 1940 (healthy 39/40/44), 1933(53); old 1932, 1936, 1935, 1934, 1931, 1946, 1943 (healthy 68/71/75). Youngest included donor checked against metadata: **Sample_1939, age 27, diabetes** = root donor (age-anchored; age tests are descriptive only).
**Note.** `obs['cell_type_flag']` does not exist in the processed files; flags were taken from `de_markers/celltype_labels.csv` (flag per bubble) and `unknown` was dropped (same cells as the DE stage).

##### Groups
GRN tag -> obs['cell_type'] (1:1, no merges): cardiomyocytes, endocardial_cells -> 'endocardial cells', endothelial_cells -> 'endothelial cells', fibroblasts, macrophages, pericytes.
Run: cardiomyocytes (11 donors; no donor 1950 cells >=20; healthy 2 young/3 old), endocardial, endothelial, fibroblasts, pericytes (12 donors, healthy 3/3).
**Skipped: macrophages** (only 8 donors >=20 cells after flag/unknown removal; healthy young donors = 1 < 2). Hub TFs listed for macrophages and smooth muscle cells in hub_tfs.csv were therefore not tested (SMC is not on the task list).

##### Matrices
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

##### Donor separation
UMAPs (output/umap_donor_*.png) show cardiomyocytes and fibroblasts clustering mostly by donor; median share of same-donor neighbours among 30 (chance ~0.1): cardiomyocytes 0.83, fibroblasts 0.63, endocardial 0.43, pericytes 0.37, endothelial 0.33. So the cardiomyocyte and fibroblast axes are mainly a donor-level ordering. Endothelial and pericyte axes are driven by a small set of outlier cells (endothelial: ~48 cells at pseudotime ~1 in a separate island, mixed donors).

##### Results
Root stability (Spearman of 4 alt. roots vs main): 1.0 for all, except cardiomyocytes min 0.76 and pericytes min -0.56 (unstable). Palantir vs DPT: cardiomyocytes 0.90, endocardial 0.85, fibroblasts 0.78, endothelial 0.72, pericytes 0.21. Correlation with total_counts/pct_mt: |rho| <= 0.22 in all (largest: pericytes counts 0.22, fibroblasts 0.17, cardiomyocytes mt 0.18).
Donor-level age tests: no cell type passes (all-donor p 0.14-0.51). Only pericytes healthy-only gives rho 0.89, p 0.03, but its axis is unstable (root rho -0.56, DPT 0.21), all-donor p=0.14, so not counted. All cell types labelled "axis does not follow age" in genes/regulons/hub tables.
Gene/regulon tests: per-donor Spearman, summarized across donors (consistent = same sign in >=80% of donors, >=5 donors). No MAGIC. AUCell only covers SCENIC-sampled cells; matched cells: cardiomyocytes 3105/6328, endocardial 1500/2382, endothelial 4129/6673, fibroblasts 5867/8933, pericytes 1131/2548 (per donor in the regulon table). Genes with no symbol remain as Ensembl IDs.
Counts-layer check: all non-negative integers and equal to the processed files' counts. The extra "per-cell sum of counts > sum of X" check fails for many cells (e.g. 60% of endothelial) because log1p of CP10k of a single count is above 1 for low-depth cells; this is not a mismatch in counts.

##### Re-runs
None: every cell type ran once (seed 0). Nothing tuned after seeing ages. Reprogramming (Yamanaka) trajectories: no such samples; not looked for.

## 6. In silico TF perturbation (CellOracle)

_Hub TFs vs random TFs._ Folder: `analysis_results/perturbation_20261209_055540`

![fig8_null_cardiomyocytes](figures/perturbation_fig8_null_cardiomyocytes.png)

![fig8_null_endothelial_cells](figures/perturbation_fig8_null_endothelial_cells.png)

![fig8_null_fibroblasts](figures/perturbation_fig8_null_fibroblasts.png)

![fig8_null_pericytes](figures/perturbation_fig8_null_pericytes.png)

### Decision log (`perturbation_decision_log.md`)

#### Perturbation decision log (CellOracle, heart)

**Inputs (this pipeline run 20261209_021453).** Pseudotime `analysis_results/pseudotime_20261209_054555`; GRN `analysis_results/grn_20261209_022950` (hub_tfs.csv, regulons_<tag>.csv). Output: `analysis_results/perturbation_20261209_055540`. Inputs were not edited.
**Checks.** Sample_1941 is absent from all pseudotime h5ads. Age groups are `young`/`old` as recorded in the pseudotime output (split <55 / >=55); not reassigned; root donor Sample_1939 unchanged.
**Software.** CellOracle 0.18.0 in `.venv-celloracle` (run via the fixed `src/06_perturbation/run_celloracle.py`). Base GRN: CellOracle human promoter base GRN (`hg19_gimmemotifsv5_fpr2`), no matched ATAC available.
**Settings.** `--gene-set hubs_targets` (HVGs + hub TFs + regulon targets, rebuilt from processed h5ad), `--n-null 100`, null seed 0, n_jobs 8, 50 PCs, KNN k=30, GRN alpha 10, 20 bagging, 3 propagation steps. Raw counts layer, gene symbols. Each cell type run once, in sequence; logs in `celloracle_<tag>.log`.
**Pre-specified mode:** KO if direction_activity = up_with_age, OE if down_with_age. Each TF counted once; KO and OE are near mirror images (effect correlation -0.95 to -1.0).

##### Per cell type
| cell type | donors young/old (healthy y/o) | genes | hubs | simulated | skipped |
|---|---|---|---|---|---|
| cardiomyocytes | 4/7 (2/3) | 2586 | 3 | 3 (FOSL2, HLTF, NFIA) | none |
| endocardial cells | - | - | 0 | - | **No run**: hub_tfs.csv has no endocardial hub TFs; runner stopped with "No hub TF candidates" (exit 1). No h5ad problem. |
| endothelial cells | 5/7 (3/3) | 1965 | 1 | 1 (ATF3) | none |
| fibroblasts | 5/7 (3/3) | 2367 | 10 | 9 | CHD1 (not in base GRN) |
| macrophages | - | - | 2 listed | 0 | **Skipped by pseudotime stage** (8 donors >=20 cells; only 1 healthy young donor); no h5ad |
| pericytes | 5/7 (3/3) | 2117 | 5 | 4 | CHD1 (not in base GRN) |

##### Results (exploratory; pre-specified mode, reversal cosine, percentile vs 100 random TFs)
Smallest possible p is about 0.01. Summary: `perturbation_summary.csv`; figures `fig8_null_<tag>.png`.
- Endothelial ATF3 KO: all-donor cos 0.40, 100th pct (p 0.01, BH across all hubs 0.08); healthy-only cos -0.05, 6th pct. Not consistent across scoring.
- Fibroblast WT1 KO: all 0.29 (100th, p 0.01); healthy 0.33 (91st, p 0.10).
- Fibroblast FOSL2 KO: all 0.15 (94th, p 0.07); healthy 0.51 (100th, p 0.01). ARNT KO: all 0.14 (90th); healthy 0.48 (98th, p 0.03).
- Cardiomyocyte NFIA OE: all 0.21 (95th, p 0.06); healthy 0.33 (97th, p 0.04). FOSL2 KO and HLTF OE: low/negative.
- Pericytes: all four hubs within the random range (p 0.22-0.51 all donors).
- Negative or near-zero in fibroblast EGR1, KLF3 (all donors), FOS and others; these are not negative biology, only no support in this model.
- No result has BH < 0.05 across all hubs (min 0.084).

##### Limitations
Few donors (11-12), weak age signals (no regulon passed FDR in GRN stage; no pseudotime age test passed). Pseudotime is an expression-derived coordinate, not an aging score; cardiomyocyte and fibroblast axes mainly reflect donor ordering. Hubs were selected for age-associated activity and their regulon targets were added to the gene space, so beating random TFs partly reflects selection; null TFs not matched on expression/out-degree (recorded in null score files). Healthy-only score uses healthy old donors' shifts but the network includes all donors. Promoter base GRN, not cell-type-specific. Predictions are computational hypotheses, not experimental perturbations, and do not show rejuvenation. Many hubs tested (17), nominal p-values unadjusted unless stated.

## 7. Candidate prioritization

_From hub TFs to bench candidates._ Folder: `analysis_results/validation_20261209_062818`

![fig9_funnel](figures/validation_fig9_funnel.png)

See [validation_plan.md](validation_plan.md).

### Decision log (`validation_decision_log.md`)

#### Validation decision log (Step 5)

**Status: proposal stage. Nothing was tested; no candidate is validated.**

- **Perturbation run used:** `analysis_results/perturbation_20261209_055540` (the run named for this pipeline run 20261209_021453; also the newest with `perturbation_summary.csv`). Its decision log was read first. The folder was not modified. GRN input for the funnel: `analysis_results/grn_20261209_022950/hub_tfs.csv`.
- **Output folder:** `analysis_results/validation_20261209_062818`.
- **Scripts (fixed):** `src/07_validation/prioritize_candidates.py` and `src/07_validation/query_dgidb.py`, default thresholds unchanged: alpha 0.05, near-miss 0.10. No new simulation, no re-scoring, no processed h5ad used.
- **Candidate counts:** 28 hub (cell type, TF) pairs in the GRN stage; 17 simulated (endocardial cells and macrophages had no run; CHD1 not in base GRN). Pre-specified mode only, each TF once per cell type. 2 have all-donor p<0.05 (fibroblast WT1, endothelial ATF3); 0 beat the null at p<0.05 in both scorings; 3 near misses (both p<0.10); **0 pass BH q<0.05** (smallest q 0.084).
- **Shortlist (3, why):** shortlist = beats null in both scorings OR near miss; all three are near misses.
  1. cardiomyocytes NFIA overexpression: all cos 0.210 p 0.059 q 0.295; healthy cos 0.332 p 0.040 q 0.224.
  2. fibroblasts FOSL2 knockout: all cos 0.153 p 0.069 q 0.295; healthy cos 0.507 p 0.010 q 0.168. **Stress gene.**
  3. fibroblasts WT1 knockout: all cos 0.287 p 0.010 q 0.084; healthy cos 0.332 p 0.099 q 0.264.
- **Not shortlisted, worth noting:** fibroblast ARNT KO (all p 0.109, healthy p 0.030) just misses; endothelial ATF3 KO has all-donor p 0.010 (q 0.084) but healthy-only cosine -0.05 (p 0.94), so it is inconsistent and is also a stress gene. Fibroblast FOS and EGR1, pericyte FOSL2 and JUNB, fibroblast NFIL3 and cardiomyocyte FOSL2 are stress-flagged but not shortlisted.
- **Stress-gene flag among shortlist:** FOSL2 (fibroblasts) only. WT1 is not flagged, but its regulon's age-up markers include NR4A1/2/3 and NFIL3. All stress-flagged hub rows (FOSL2 x3 cell types, JUNB, NFIL3, FOS, ATF3, EGR1) are in `candidate_table.csv` with `stress_gene = True`.
- **DGIdb:** endpoint `https://dgidb.org/api/graphql`. NFIA and WT1 were queried live on 2026-12-09 (06:28 UTC); FOSL2 was served from the cache (queried 2026-12-07). The query worked, with no failures. Cache: `analysis_results/validation_cache/dgidb_cache.json` (also holds older entries for other genes, not used here).

| gene | interactions | approved drugs |
|---|---|---|
| NFIA | 0 | 0 |
| FOSL2 | 0 | 0 |
| WT1 | 14 | 7 (cytarabine, daunorubicin liposomal, deferoxamine, DMSO, halofuginone, sirolimus, tretinoin) |

  Empty results for NFIA and FOSL2 are expected for TFs. WT1 records have no directionality and are cancer-related or general, so none is proposed as a perturbation.
- **Figure:** `fig9_funnel.png` (made with `rf.fig_candidate_funnel`, not restyled). Its bar labelled "shortlisted (both scorings)" counts the 3 near misses (both p<0.10), not hits at p<0.05; read it with the text above.
- **Limitations carried over:** few donors (5 young / 7 old, healthy 3 vs 3; cardiomyocytes 4/7); weak age signals (no regulon passed FDR; no pseudotime age test passed); pseudotime is not an aging score; hubs were selected for age activity and their targets added to the gene space, so beating random TFs is partly selection; null TFs not matched on expression/out-degree; smallest possible p about 0.01 (100 nulls); 17 hubs tested, nominal p unadjusted; healthy-only score uses a network fitted on all donors (consistency, not replication); KO and OE are mirror images of one linear model; generic hg19 promoter base GRN with no ATAC; tissue-fitted model, not cultured cells. Predictions are computational hypotheses and do not show rejuvenation.
- **Own reasoning, not checked here:** clocks and their validation in cell types, cell models, delivery routes, positive controls and literature recollections in `validation_plan.md`.
