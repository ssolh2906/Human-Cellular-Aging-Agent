# Human cellular aging: pipeline report

Run `20261211_084736`, built 2026-12-12 00:29. Every result here is exploratory: few donors, age overlaps with disease, and see each stage's log for what passed multiple-testing correction.

| Stage | Results folder | Source |
|---|---|---|
| qc | `analysis_results/qc_20261211_084749` | run |
| bubbletree | `analysis_results/bubbletree_20261211_085325` | run |
| de_markers | `analysis_results/de_markers_20261211_085439` | run |
| grn | `analysis_results/grn_20261211_085941` | run |
| pseudotime | `analysis_results/pseudotime_20261211_232334` | run |
| perturbation | `analysis_results/perturbation_20261211_233155` | run |
| scgpt | `analysis_results/scgpt_20261212_000405` | run |
| validation | `analysis_results/validation_20261212_002816` | run |

## 1. QC and normalization

_Cells kept per sample._ Folder: `analysis_results/qc_20261211_084749`

![fig2_qc_cells](figures/qc_fig2_qc_cells.png)

### Decision log (`qc_decision_log.md`)

#### QC decision log (heart, run qc_20261211_084749)

| sample | age | tissue | format | cells before | cells after | doublets | genes kept | QC thresholds | PCs (neighbors) | status |
|---|---|---|---|---|---|---|---|---|---|---|
| Sample_1931 | 68 | heart | 10x 5' v1 | 8763 | 8738 | 15 | 16288 | genes 500–3764, counts ≥800, mito <5% | 20 (30) | ok |
| Sample_1932 | 58 | heart | 10x 5' v1 | 5431 | 5400 | 20 | 16612 | genes 500–4037, counts ≥800, mito <5% | 19 (20) | ok |
| Sample_1933 | 53 | heart | 10x 5' v1 | 1744 | 1741 | 3 | 14868 | genes 500–3663, counts ≥800, mito <5% | 18 (15) | ok |
| Sample_1934 | 62 | heart | 10x 5' v1 | 3849 | 3847 | 2 | 15685 | genes 500–4161, counts ≥800, mito <5% | 21 (20) | ok |
| Sample_1935 | 61 | heart | 10x 5' v1 | 2798 | 2797 | 1 | 15156 | genes 500–3666, counts ≥800, mito <5% | 19 (15) | ok |
| Sample_1936 | 60 | heart | 10x 5' v1 | 3965 | 3959 | 2 | 15449 | genes 500–3665, counts ≥800, mito <5% | 16 (20) | ok |
| Sample_1939 | 27 | heart | 10x 5' v1 | 11813 | 11787 | 21 | 16747 | genes 500–4378, counts ≥800, mito <5% | 19 (30) | ok |
| Sample_1940 | 44 | heart | 10x 5' v1 | 3967 | 3963 | 2 | 15649 | genes 500–4580, counts ≥800, mito <5% | 19 (20) | ok |
| Sample_1941 | 9 | heart | 10x 5' v1 | 5337 | 5327 | 9 | 16337 | genes 500–4103, counts ≥800, mito <5% | 20 (20) | ok |
| Sample_1943 | 75 | heart | 10x 5' v1 | 5535 | 5526 | 8 | 16449 | genes 500–4552, counts ≥800, mito <5% | 23 (20) | ok |
| Sample_1945 | 39 | heart | 10x 5' v1 | 5899 | 5893 | 3 | 15955 | genes 500–4138, counts ≥800, mito <5% | 18 (20) | ok |
| Sample_1946 | 71 | heart | 10x 5' v1 | 8869 | 8851 | 15 | 16595 | genes 500–4172, counts ≥800, mito <5% | 19 (30) | ok |
| Sample_1950 | 40 | heart | 10x 5' v1 | 2899 | 2894 | 2 | 15415 | genes 500–4029, counts ≥800, mito <5% | 18 (15) | ok |

**Common settings:** genes in ≥3 cells; Scrublet (`random_state=0`) on raw counts after the cell filter; normalize to 1e4 + log1p; 2000 HVGs (seurat flavor), PCA on HVGs only (X stays full), UMAP `random_state=0`. PCs chosen from the variance-ratio plot (PCs above 1.5× the tail median, clipped to 15–40); neighbors 15/20/30 for <3000 / <8000 / larger samples.

**Findings / skipped steps**
- All 13 heart samples arrived as raw integer counts, but they look already filtered by the authors: all cells have ≥~600 genes and ~950–9500 counts, and mito is ≤5%. So my cut-offs removed almost nothing (0–11 cells per sample). No sample was normalized, so none was skipped for that reason.
- Mito fraction is very low (median ~0.3%), which suggests nuclei. So I did not raise the mito cut-off for cardiomyocytes. 5% matches the upper limit already in the data.
- Doublet rates are 0–0.4%, far below 20%. The data were probably doublet-filtered already. Scrublet still ran and its calls were removed. Score histograms (checked for 1931, 1933) show no clear second mode.
- Brain samples were out of scope and not touched.

**Re-runs:** none, apart from settling the approach on 1931 and 1933 first. The final code is the same for all 13 samples.

## 2. Clustering and young/old grouping

_Donors by age and disease, with the young/old split._ Folder: `analysis_results/bubbletree_20261211_085325`

![fig1_donors_heart](figures/bubbletree_fig1_donors_heart.png)

### Decision log (`bubbletree_decision_log.md`)

#### Bubbletree decision log (heart)
QC folder used: analysis_results/qc_20261211_084749. Tree folder: /app/analysis/bubbletree_20261211_085335

##### Age grouping
Heart only. Cut at 53: young < 53 (ages 9, 27, 39, 40, 44; n=5), old ≥ 53 (53–75; n=8). The cut sits in the widest gap in the middle of the age range (44 to 53), which leaves 5 vs 8 donors.
Overlap with disease: all 6 healthy donors are 39–44 (young) or 68–75 (old), but 6 of 7 diseased donors are old except two young ones (9 y DCM, 27 y diabetes). Old is mostly diabetes/DCM, so age and disease are partly confounded. Sex is mixed in both groups. All samples are one chemistry (10x 5' v1).

##### Samples (Leiden, random_state=0, igraph)
| sample | age | tissue | age group | resolution | bubbles | largest bubble | status |
|---|---|---|---|---|---|---|---|
| Sample_1931 | 68 | heart | old | 0.5 | 10 | 21% | ok |
| Sample_1932 | 58 | heart | old | 0.5 | 13 | 32% | ok |
| Sample_1933 | 53 | heart | old | 0.5 | 11 | 33% | ok |
| Sample_1934 | 62 | heart | old | 0.5 | 12 | 18% | ok |
| Sample_1935 | 61 | heart | old | 0.5 | 14 | 23% | ok |
| Sample_1936 | 60 | heart | old | 0.5 | 10 | 28% | ok |
| Sample_1939 | 27 | heart | young | 0.5 | 12 | 30% | ok |
| Sample_1940 | 44 | heart | young | 0.5 | 12 | 22% | ok |
| Sample_1941 | 9 | heart | young | 0.5 | 12 | 26% | ok |
| Sample_1943 | 75 | heart | old | 0.5 | 16 | 17% | ok |
| Sample_1945 | 39 | heart | young | 0.5 | 11 | 29% | ok |
| Sample_1946 | 71 | heart | old | 0.5 | 11 | 29% | ok |
| Sample_1950 | 40 | heart | young | 0.5 | 15 | 26% | ok |

##### Re-runs
None. Resolution 0.5 was tried against 0.3 and 1.0 on Sample_1933 (7 / 11 / 15 clusters) and 0.5 kept for all. Every sample has 10–16 bubbles and the largest holds 17–33% of cells. Plots viewed for 1933, 1939, 1943: look fine. Several tiny bubbles (10–30 cells) exist in some samples.

## 3. Cell types and young vs old DE

_Cell type composition, volcano plots, top genes per donor._ Folder: `analysis_results/de_markers_20261211_085439`

![fig3_celltype_composition_heart](figures/de_markers_fig3_celltype_composition_heart.png)

![fig4_volcano_heart_cardiomyocytes](figures/de_markers_fig4_volcano_heart_cardiomyocytes.png)

![fig4_volcano_heart_endocardial_cells](figures/de_markers_fig4_volcano_heart_endocardial_cells.png)

![fig4_volcano_heart_endothelial_cells](figures/de_markers_fig4_volcano_heart_endothelial_cells.png)

![fig4_volcano_heart_fibroblasts](figures/de_markers_fig4_volcano_heart_fibroblasts.png)

![fig4_volcano_heart_lymphatic_cells](figures/de_markers_fig4_volcano_heart_lymphatic_cells.png)

![fig4_volcano_heart_macrophages](figures/de_markers_fig4_volcano_heart_macrophages.png)

![fig4_volcano_heart_mast_cells](figures/de_markers_fig4_volcano_heart_mast_cells.png)

![fig4_volcano_heart_neurons](figures/de_markers_fig4_volcano_heart_neurons.png)

![fig4_volcano_heart_nk_cells](figures/de_markers_fig4_volcano_heart_nk_cells.png)

![fig4_volcano_heart_pericytes](figures/de_markers_fig4_volcano_heart_pericytes.png)

![fig4_volcano_heart_smooth_muscle_cells](figures/de_markers_fig4_volcano_heart_smooth_muscle_cells.png)

![fig4_volcano_heart_t_cells](figures/de_markers_fig4_volcano_heart_t_cells.png)

![fig5_genes_heart_cardiomyocytes](figures/de_markers_fig5_genes_heart_cardiomyocytes.png)

![fig5_genes_heart_endocardial_cells](figures/de_markers_fig5_genes_heart_endocardial_cells.png)

![fig5_genes_heart_endothelial_cells](figures/de_markers_fig5_genes_heart_endothelial_cells.png)

![fig5_genes_heart_fibroblasts](figures/de_markers_fig5_genes_heart_fibroblasts.png)

![fig5_genes_heart_lymphatic_cells](figures/de_markers_fig5_genes_heart_lymphatic_cells.png)

![fig5_genes_heart_macrophages](figures/de_markers_fig5_genes_heart_macrophages.png)

![fig5_genes_heart_mast_cells](figures/de_markers_fig5_genes_heart_mast_cells.png)

![fig5_genes_heart_neurons](figures/de_markers_fig5_genes_heart_neurons.png)

![fig5_genes_heart_nk_cells](figures/de_markers_fig5_genes_heart_nk_cells.png)

![fig5_genes_heart_pericytes](figures/de_markers_fig5_genes_heart_pericytes.png)

![fig5_genes_heart_smooth_muscle_cells](figures/de_markers_fig5_genes_heart_smooth_muscle_cells.png)

![fig5_genes_heart_t_cells](figures/de_markers_fig5_genes_heart_t_cells.png)

### Decision log (`de_markers_decision_log.md`)

#### DE markers decision log (heart)
Trees: analysis/bubbletree_20261211_085335 (from bubbletree log of run 20261211_085325); processed data from output/processed_h5ad. 13 heart donors, all trees and files present.

##### Cell-type labels
Per bubble, mean log-norm expression of marker sets (14 types from metadata, `celltype_labels.csv`) was scaled per gene (0-1, pooled over all bubbles, floor 0.5), averaged per set; best set wins. Unknown if score <0.3 or margin to the 2nd <0.05. Viewed a tree coloured by TNNT2 as a check.
Result: 159 bubbles, 6 `unknown` (small cardiomyocyte/SMC-like or monocyte/macrophage mixes), 28 flagged (16 low mean counts, 7 low-confidence/possibly mixed incl. some of the unknown).
Vascular endothelium was split into `endocardial cells` (NPR3/SMOC1 high) and `endothelial cells` (pan-endothelial only; not in the metadata list). No B cells found (CD79A/MS4A1 absent). RGS5 and MYH11 are not in the data. Neither pericyte vs SMC nor macrophage vs monocyte is a clean split. `cell_type` was written to obs of all 13 processed files.

##### Comparisons (pseudobulk, donors per group young/old; all | healthy)
cardiomyocytes, endocardial, endothelial, fibroblasts, macrophages, pericytes: 5/8 | 3/3. smooth muscle: 4/2 | 3/2. neurons: 4/4 | 2/2. lymphatic: 3/5 | skipped (1/2). mast cells: 3/3 | skipped (2/1). t cells: 3/3 | skipped (1/2). nk cells: 2/3 | skipped (2/1). 
Skipped entirely: adipocytes (0 young donors), monocytes (1 per group), unknown. 4 sample x cell type pieces dropped for <20 cells (SMC 1933, neurons 1933/1935/1940).
Healthy donors: young 1940, 1945, 1950 (39-44); old 1931, 1943, 1946 (68-75). Non-healthy: diabetes/DCM, mostly old (6 of 7), so age and disease are partly confounded in the all-donor model. Sex is also unbalanced (old 5F/3M, young 1F/4M).

##### Method
Summed `layers['counts']` per sample x cell type, genes with <10 total counts dropped, PyDESeq2 `~age_group`, contrast old vs young, BH padj. Healthy-only is a separate model. Genes missing in a sample's filtered matrix were counted as 0 (gene sets differ per sample). No fallback test.
Marker list = padj<0.1 in the all or healthy model, OR (p<0.01 and |log2FC|>0.5 in all donors, same direction and p<0.05 in healthy). Direction = sign of all-donor LFC. XIST/KDM5D and unmapped ENSG IDs removed (sex / no symbol). "Holds healthy" = same sign and healthy p<0.05. Continuous check: Spearman of donor CPM vs age (|rho|>=0.5, same direction). `robust` = holds healthy + >=2 cell types + continuous OK + not single-donor-driven (top donor >60% of the higher group's CPM).

##### Markers (381 gene x direction rows; 22 robust)
| direction | category | n (robust) | examples |
|---|---|---|---|
| up | senescence | 3 (1) | PTCHD4, MIR34AHG, EDA2R |
| up | inflammation/SASP | 9 (2) | LITAF, NFIL3, NLRP1, CFH |
| up | stress/dysfunction | 9 (0) | FOSL2, NR4A1, ATF3 |
| up | metabolism/OXPHOS | 8 (0) | ELOVL7, PAPSS2, PDK3 |
| up | proteostasis | 6 (0) | FBXO34, FBXO32, UBE2QL1 |
| up | other | 212 (14) | PRUNE2, PDE4D, CP, XG |
| down | inflammation/SASP | 8 (0) | SOCS2, CCL21, CD38 |
| down | metabolism/OXPHOS | 15 (1) | CD36, FABP4, PSAT1 |
| down | stress/dysfunction | 8 (0) | FTL, HIGD1B, GSTA4 |
| down | proteostasis | 4 (0) | HSPB1, CRYAB, STX16 |
| down | other | 99 (4) | LRFN5, CCDC85B, CCDC144A, CADM2 |
Only 26 gene hits have padj<0.05 (all donors). CDKN1A/CDKN2A, IL6, CXCL8, B2M and OXPHOS genes did not show up. No mitochondrial gene hits.

##### Re-runs / checks
First labelling used z-scored marker means; it called endothelial bubbles "b cells" (sparse CD79B/CD19 noise), so I redid it with the scaled score and NaN->0. Single-donor check on top-6 genes per cell type: RELN (endocardial, one donor 83%), small cell types (nk, t, mast, SMC) are driven by 1-2 donors; sex genes in nk cells. Flagged in `age_markers.csv` (`single_donor_driven`).

## 4. Gene regulatory networks (SCENIC)

_Hub TF regulon activity vs age._ Folder: `analysis_results/grn_20261211_085941`

![fig6_regulon_heatmap](figures/grn_fig6_regulon_heatmap.png)

### Decision log (`grn_decision_log.md`)

#### GRN (SCENIC) decision log - heart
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

## 5. Pseudotime (Palantir)

_Donor mean pseudotime vs age (descriptive)._ Folder: `analysis_results/pseudotime_20261211_232334`

![fig7_pseudotime_by_age_heart](figures/pseudotime_fig7_pseudotime_by_age_heart.png)

### Decision log (`pseudotime_decision_log.md`)

#### Pseudotime decision log (heart) - Palantir, age-anchored root
**Folders:** de_markers `analysis_results/de_markers_20261211_085439` (the same one the GRN log names; age_markers.csv are exploratory candidates, almost nothing passed FDR). GRN `analysis_results/grn_20261211_085941`. Age groups from `analysis_results/bubbletree_20261211_085325/age_groups.csv`: young < 53 y, old >= 53 y (same as GRN). All 13 heart donors are 10x 5' v1, one study (35959412), so no chemistry/study batch effect to flag; no donor batch correction done. No Yamanaka/reprogramming samples in this data set; none looked for.
**GRN tag -> obs['cell_type']:** heart_cardiomyocytes->cardiomyocytes, heart_endocardial_cells->endocardial cells, heart_endothelial_cells->endothelial cells, heart_fibroblasts->fibroblasts, heart_macrophages->macrophages, heart_neurons->neurons, heart_pericytes->pericytes, heart_smooth_muscle_cells->smooth muscle cells (the 8 tags with regulons_*.csv; seed1 file ignored as a tag).

**Excluded donor:** Sample_1941 (9 y, dilated cardiomyopathy). A child; 18 y gap to the next youngest (27 y), the biggest gap in the age list (all other gaps <= 12 y). Decided from metadata only. No other exclusions.
**Healthy donors (normal):** young 1940 (44), 1945 (39), 1950 (40); old 1931 (68), 1943 (75), 1946 (71).
**Root donor:** Sample_1945, 39 y, female, normal; youngest included healthy donor. Youngest included donor overall: Sample_1939, 27 y, male, diabetes (gap 12 y). 1939 is the only included donor younger than the root; kept in every analysis, not used as root because it is not healthy. Same root donor for all cell types.

**Groups:** all 8 GRN cell types pass (>=2 healthy donors per age group, >=20 cells per donor, root donor present); none skipped. Unknown and flagged cells removed. `cell_type_flag` is NOT in the processed files, so flags were taken from `analysis_results/de_markers_20261211_085439/celltype_labels.csv` (flag per sample x bubble, joined on obs['leiden']). This removes many pericyte cells (1764; whole bubbles flagged low counts), so pericytes keep 7 donors. Donors with <20 unflagged cells of a type are dropped from that type. Cap per donor = lower quartile of donor counts clipped to 200-300 (as GRN), cell sampling seed 0; Palantir seed 0.
Cells x HVG, donors, cap, max/min donor, PCs: see `pseudotime_input_summary.csv` (cardiomyocytes 3495 x 2000, 12 donors, cap 300, 1.5; endocardial 2197, 12, 200, 2.9; endothelial 3207, 11, 300, 1.4; fibroblasts 3600, 12, 300, 1.0; macrophages 3596, 12, 300, 1.0; neurons 326, 6, 200, 3.6; pericytes 1937, 7, 300, 2.2; SMC 674, 5, 200, 2.3).
**Method:** genes common to all donors of the type; XIST/TSIX/chrY removed; 2000 HVGs (seurat, pooled, no age markers added; 8-69 age markers fall in the HVG set per type by chance of being variable); scaled PCA on pooled cells; PCs = count of the first 50 with variance > 2x the mean of the last 10, clipped to 10-30 -> 10 PCs (12 for macrophages). Diffusion components 10, multiscale components 2-8 (see tests). No post-hoc reversal; raw root-defined values stored as `pseudotime_age`, `dpt_pseudotime_age`. Cell index is `<id>_<barcode>` (e.g. `1945_TWCM-11-256_...`, what run_celloracle.py expects); AUCell indexes (`Sample_<id>_<barcode>`) were converted by dropping `Sample_`.
**Donor grouping (median share of 30 nearest neighbours from the same donor; chance 0.08-0.22):** cardiomyocytes 0.69, endocardial 0.41, endothelial 0.31, fibroblasts 0.41, macrophages 0.38, neurons 0.41, pericytes 0.45, SMC 0.55. Cells cluster strongly by donor in every type, so pseudotime partly orders donors; read it at donor level.
**Root cells:** medoid of Sample_1945 in multiscale space (in the runner logs). Root stability is poor in 6 of 8 types (min Spearman vs alternative roots: endocardial 0.77, endothelial -0.56, fibroblasts -0.02, macrophages -0.43, neurons -0.31, pericytes 0.07, SMC -0.10; cardiomyocytes 1.00). Palantir vs DPT rho 0.30-0.80. Spearman with total_counts up to 0.50 (cardiomyocytes), 0.34 neurons, 0.32 fibroblasts; with pct mito |rho| <= 0.21.
**Re-runs:** none. Each runner call ran once (all returned `done`).
**Gene/regulon tests:** per-donor Spearman, then median rho and sign agreement (consistent = same sign in >=75% of donors); sign-test p BH-adjusted. Expression is not imputed. HVGs make up the space that defines the axis, so gene-vs-pseudotime results are circular and descriptive. AUCell only covers SCENIC-sampled cells (per-donor matches in `aucell_matched_cells_per_donor.csv`; pericytes 614 of 1937 cells, others 70-100%).

##### Summary
Pseudotime is a root-anchored coordinate, not independent evidence of aging.
| cell type | all donors rho (p) | healthy rho (p) | verdict |
|---|---|---|---|
| cardiomyocytes | -0.11 (0.73) | -0.03 (1.00) | axis does not follow age |
| endocardial cells | -0.03 (0.94) | -0.03 (1.00) | axis does not follow age |
| endothelial cells | +0.06 (0.86) | -0.37 (0.50) | axis does not follow age |
| fibroblasts | +0.57 (0.06) | +0.77 (0.10) | borderline (rho>0 all/healthy, p=0.055 / 0.10; unstable root) |
| macrophages | +0.01 (0.99) | -0.31 (0.56) | axis does not follow age |
| neurons | +0.89 (0.03) | +0.80 (0.33) | follows age (weak: few donors, unstable root) |
| pericytes | +0.00 (1.00) | -0.20 (0.78) | axis does not follow age |
| smooth muscle cells | +0.50 (0.45) | +0.20 (0.92) | axis does not follow age |

- Only neurons (6 donors, 326 cells, 2 multiscale components, unstable root) and fibroblasts (borderline) lean toward age; for neurons the healthy-only test has 4 donors and cannot reach p < 0.08. The other six: axis does not follow age.
- Genes: many HVGs keep their sign in >=75% of donors (circular, since HVGs build the axis). Strongest: endothelial TSHZ2, LYST, NR2F2-AS1 (rise); macrophages NAV2, SCN9A, FGF13 (rise), CD74 (fall); cardiomyocytes FHL1, GRIK2, PDK4 (rise). Age-marker direction matched along the axis in 22/32 (cardiomyocytes), 35/41 (fibroblasts), 7/7 (neurons), 52/64 (SMC), 3/11 (endocardial) of the consistent markers; only meaningful where the axis follows age.
- Regulons: endothelial PPARG(+) falls, FOXP1/NR2F2/ZBTB7C rise; macrophages THRB, MAF, NFIA rise; cardiomyocytes NFIB, ZBTB20 rise.
- Hub TFs: most hub regulons are almost flat along pseudotime (|median rho| < 0.1). Ten with a consistent change (FOXP1 endothelial/fibroblasts, FOSL2, FOS/BHLHE40/GATA6 pericytes, NFIA/TCF7L2/RARB SMC, ETS2 macrophages) all agree with the GRN direction. GRN age effects themselves were not significant after FDR. Only cardiomyocyte NFIA could be checked against seed 1 (found); other types `not_tested`.
- Unsure: small types (neurons, SMC, pericytes) have 5-7 donors; unstable roots; the 12-y root gap to the youngest (diseased) donor; flag-based filtering shrinks pericytes; ~3 healthy donors per group.

## 6. In silico TF perturbation (CellOracle)

_Hub TFs vs random TFs._ Folder: `analysis_results/perturbation_20261211_233155`

![fig8_null_heart_cardiomyocytes](figures/perturbation_fig8_null_heart_cardiomyocytes.png)

![fig8_null_heart_endocardial_cells](figures/perturbation_fig8_null_heart_endocardial_cells.png)

![fig8_null_heart_endothelial_cells](figures/perturbation_fig8_null_heart_endothelial_cells.png)

![fig8_null_heart_fibroblasts](figures/perturbation_fig8_null_heart_fibroblasts.png)

![fig8_null_heart_macrophages](figures/perturbation_fig8_null_heart_macrophages.png)

![fig8_null_heart_pericytes](figures/perturbation_fig8_null_heart_pericytes.png)

![fig8_null_heart_smooth_muscle_cells](figures/perturbation_fig8_null_heart_smooth_muscle_cells.png)

### Decision log (`perturbation_decision_log.md`)

#### Perturbation decision log (CellOracle, heart)
**Inputs:** pseudotime `analysis_results/pseudotime_20261211_232334` (pseudotime_heart_<type>.h5ad, excluded_samples.txt = Sample_1941, passed via --exclude-samples); GRN `analysis_results/grn_20261211_085941` (hub_tfs.csv, regulons_*.csv). Run 20261211_084736. Heart only (all 13 donors are heart, one study, 10x 5' v1). Age groups taken as recorded in the pseudotime h5ad (young <53 y, old >=53 y); not reassigned. Pseudotime root unchanged. Pseudotime coordinate not used as an aging score.
**Software:** CellOracle 0.18.0 in `.venv-celloracle`. Base GRN: CellOracle human promoter base GRN `hg19_gimmemotifsv5_fpr2` (not cell-type specific, no ATAC).
**Settings (fixed runner defaults):** gene set hubs_targets (HVG + hub TFs + their regulon targets, rebuilt from processed h5ad; HVG count check r=1.0 passed), 50 PCs, KNN k=30, ridge alpha 10, 20 bagging, 3 propagation steps, 8 jobs, 100 random non-hub null TFs (seed 0), KO + moderate OE. Primary test = pre-specified mode (KO if up_with_age, OE if down_with_age). KO and OE effects are near mirror images (correlation -0.97 to -1.00), so each TF counts once.
**Donors:** typically 4 young / 7-8 old (3 healthy young / 3 healthy old); pericytes 3 young / 4 old (3/2 healthy); SMC 3 young / 2 old (2/2 healthy). The healthy-only score still uses a network fitted on all donors.
**Cell types:** all 7 with hubs ran (exit 0). Skipped: neurons (pseudotime h5ad exists but hub_tfs.csv has no neuron rows: "no hub TFs"). No failures.
| cell type | hubs | simulated | skipped |
|---|---|---|---|
| cardiomyocytes | 1 | 1 | 0 |
| endocardial cells | 1 | 1 | 0 |
| endothelial cells | 1 | 1 | 0 |
| fibroblasts | 14 | 12 | CHD1, FHL2 (absent from base GRN) |
| macrophages | 1 | 1 | 0 |
| pericytes | 5 | 4 | GATA6 (absent from base GRN) |
| smooth muscle cells | 6 | 6 | 0 |
No candidate was skipped for missing expression or lack of old-model links. Skips are a model limitation, not a biological result.
**Outputs:** per-type files, perturbation_summary.csv + 3 plots, fig8_null_<tag>.png (7 figures, viewed).
##### Results (exploratory; each TF once, pre-specified mode, cosine with young-old; null percentile vs 100 random TFs)
- Nominal p<=0.05 in BOTH all-donor and healthy-only scoring: SMC TCF7L2 KO (cos 0.60/0.62, p 0.010/0.030), SMC ELF1 KO (0.47/0.49, p 0.04/0.04), SMC THRB KO (0.46/0.48, p 0.04/0.04), cardiomyocyte NFIA OE (0.31/0.48; p 0.059/0.040, all-donor just above 0.05). SMC is the most consistent type, but it has only 2 old donors (2 healthy old), the weakest model.
- All-donor only: pericytes FOS KO and BHLHE40 KO (p 0.03; healthy-only near zero/ negative, so not consistent), macrophage ETS2 OE (p 0.03; healthy-only negative), fibroblast MEIS1 KO (p 0.01; healthy p 0.40), fibroblast KLF9 OE (all p 0.01; healthy cosine -0.44, opposite), fibroblast WT1 KO (p 0.05).
- Healthy-only only: fibroblast FOS OE, FOSL2 KO, FOXP1 KO (p 0.02-0.05; all-donor negative/near zero).
- Not distinguishable from random: endocardial SMAD1, endothelial FOXP1, pericyte CREB3L2/MITF, SMC NFIA/RARB/ETS2, fibroblast ATF3/BACH2/ELF2/FOXP2/MZF1/PBX1.
- After BH across all hubs the best are about 0.086 (fibroblast MEIS1, KLF9; SMC TCF7L2); nothing is below 0.05.
- Where all-donor and healthy scores disagree in sign (fibroblast, pericyte, macrophage TFs), the direction score is not robust.
##### Limitations
Few donors (3 healthy per age group; SMC 2 old), weak age signals (no regulon passed FDR in GRN; most pseudotime axes do not follow age; unstable roots), hubs chosen for age activity and their targets added to the gene space (so beating random TFs is partly built in), null TFs not matched on expression or out-degree, linear model with KO/OE mirror images, hg19 promoter base GRN without matched ATAC, no feedback/protein effects. Empirical p is relative to random TFs in the same model; with 100 nulls the smallest p is 0.0099. Predictions are computational hypotheses, not evidence of rejuvenation and not experimental perturbations.

## 7. In silico TF perturbation (scGPT foundation model)

_The same hub TFs scored with scGPT, against CellOracle (optional stage)._ Folder: `analysis_results/scgpt_20261212_000405`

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
| heart cardiomyocytes | cuda (NVIDIA GeForce RTX 5090) | 4/8 | 1200.0 | 1.0 of 1 | 100.0 | 262.0 |  |
| heart endocardial cells | cuda (NVIDIA GeForce RTX 5090) | 4/8 | 1170.0 | 1.0 of 1 | 100.0 | 246.0 |  |
| heart endothelial cells | cuda (NVIDIA GeForce RTX 5090) | 4/7 | 1100.0 | 1.0 of 1 | 100.0 | 200.0 |  |
| heart fibroblasts | cuda (NVIDIA GeForce RTX 5090) | 4/8 | 1200.0 | 14.0 of 14 | 100.0 | 253.0 |  |
| heart macrophages | cuda (NVIDIA GeForce RTX 5090) | 4/8 | 1200.0 | 1.0 of 1 | 100.0 | 232.0 |  |
| heart neurons | cuda (NVIDIA GeForce RTX 5090) | - | nan | nan of 0 | nan | nan |  |
| heart pericytes | cuda (NVIDIA GeForce RTX 5090) | 4/3 | 700.0 | 5.0 of 5 | 100.0 | 132.0 |  |
| heart smooth muscle cells | cuda (NVIDIA GeForce RTX 5090) | 3/2 | 486.0 | 6.0 of 6 | 100.0 | 111.0 |  |

##### Results (exploratory)
- 29 hub pairs scored; all-donor p<0.05: 3; p<0.10 in both scorings: 1; BH q<0.05 across all hubs: 0.
- Compared with CellOracle (`/app/analysis_results/perturbation_20261211_233155`): 26 hubs scored by both; Spearman rho of null percentiles 0.07; same cosine sign 12/26; p<0.10 in both scorings in both models: 1.

| cell type | TF | mode | scGPT p all / healthy | CellOracle p all / healthy |
|---|---|---|---|---|
| heart smooth muscle cells | THRB | knockout | 0.069 / 0.020 | 0.040 / 0.040 |
| heart pericytes | CREB3L2 | knockout | 0.050 / 0.333 | 0.070 / 0.080 |
| heart cardiomyocytes | NFIA | overexpression | 0.129 / 0.238 | 0.059 / 0.040 |
| heart smooth muscle cells | ELF1 | knockout | 0.158 / 0.050 | 0.040 / 0.040 |
| heart smooth muscle cells | TCF7L2 | knockout | 0.545 / 0.317 | 0.010 / 0.030 |

##### Limitations
- Zero-shot: scGPT was not fine-tuned on any perturbation data, and removing or raising one gene among ~1,200 input genes moves the embedding only a little. Benchmarks report that foundation models do not beat simple baselines at predicting perturbation effects, so this is a second, differently built model view, not stronger evidence.
- The score lives in embedding space, not gene space; it cannot say which genes would change.
- Knockout only changes cells whose input contains the TF (`frac_old_cells_with_tf`); null TFs are not matched on expression.
- Same donors, hubs and selection as CellOracle, so agreement between the two models is consistency under the same selection, not independent replication.

## 8. Candidate prioritization

_From hub TFs to bench candidates._ Folder: `analysis_results/validation_20261212_002816`

![fig9_candidates](figures/validation_fig9_candidates.png)

See [validation_plan.md](validation_plan.md).

### Decision log (`validation_decision_log.md`)

#### Validation decision log (heart; proposal stage, no new simulation)

**Perturbation run used:** `analysis_results/perturbation_20261211_233155` (read its decision log first; not modified). **scGPT folder used:** `analysis_results/scgpt_20261212_000405` (its decision log read). Pipeline run 20261211_084736. Output folder `analysis_results/validation_20261212_002816`.

##### Thresholds (unchanged script defaults)
Shortlist = pre-specified mode only, same sign all-donor and healthy-only, and either empirical p<=0.05 in both scorings (`beats_null_both`) or p<0.10 in both (`near_miss`). BH q<0.05 is reported (`passes_bh`) but is not required. No thresholds were changed.

##### Result
- 26 hub TFs simulated (29 hub pairs; CHD1, FHL2, GATA6 absent from the base GRN, skipped by the perturbation stage).
- **5 shortlisted:** 3 with p<=0.05 in both scorings (SMC TCF7L2, ELF1, THRB, all KO) and 2 near misses (cardiomyocyte NFIA OE, pericyte CREB3L2 KO). **0 pass BH** (best q 0.086, TCF7L2 all-donor; healthy-only q 0.17). Everything is exploratory.
- Why: these were the only candidates with same-sign, low empirical p in both scorings. Candidates significant in only one scoring or with opposite sign (e.g. fibroblast KLF9, MEIS1) were not shortlisted.
- **scGPT** (same hubs, donors, selection; consistency not replication): agrees (p<0.10 in both scorings, `scgpt_near`) with **1 of 5** shortlisted candidates (SMC THRB). It does not agree for TCF7L2, ELF1, NFIA; CREB3L2 has all-donor p 0.050 but healthy p 0.333.

##### Stress-gene flag
Flagged hub TFs: fibroblast ATF3 (rank 12), fibroblast FOSL2 (19), pericyte FOS (23), fibroblast FOS (26). None was shortlisted, so no plan section exists for them. Their age signals may be dissection/handling artifacts. Pericyte FOS KO was all-donor only (p 0.03; healthy-only ~0); fibroblast FOS OE and FOSL2 KO were healthy-only only (p 0.02, 0.03; all-donor sign opposite). None of the five shortlisted TFs is flagged.

##### DGIdb
Endpoint `https://dgidb.org/api/graphql`; query run 2026-12-12 (system date); cache `analysis_results/validation_cache/dgidb_cache.json`. The query succeeded. Only CREB3L2 was queried live this time; the other four came from the cache written by earlier runs (their original query dates are not recorded here).
| gene | interactions | approved drugs | note |
|---|---|---|---|
| TCF7L2 | 6 | 6 | ClinPGx pharmacogenomic links, no directionality; not usable as modulators |
| ELF1 | 0 | 0 | expected for a TF |
| THRB | 109 | 28 | 15 ACTIVATING (agonists, wrong direction for KO), 1 INHIBITORY (NH-3, not approved), 93 undirected |
| NFIA | 0 | 0 | expected for a TF |
| CREB3L2 | 0 | 0 | expected for a TF |
Empty results do not mean a gene is undruggable. Suggestions for CRISPRi/CRISPRa/RNAi/mRNA are my own reasoning, not DGIdb records.

##### Figure
Drew the **dot grid** `fig9_candidates.png` (29 hub pairs <= 32). Counts: 29 hubs, 26 simulated, 5 p<0.10 both, 3 p<0.05 both, 0 BH. Technical note: `candidate_table.csv` carries cell types as "heart <type>" while `hub_tfs.csv` uses bare names (single-tissue run), so a direct call showed 0 simulated. I passed a copy of the table with the "heart " prefix removed to `rf.fig_candidate_grid` (the CSV on disk is unchanged; figure code not edited). Figure viewed.

##### Limitations carried over
Few donors (3 healthy per age group; SMC 2 old, pericytes 3/4); weak age signals (no regulon passed FDR in the GRN stage; most pseudotime axes do not follow age); hubs chosen for age activity with their targets added to the gene space; null TFs not matched on expression or out-degree; linear model with KO/OE mirror images; generic hg19 promoter base GRN, no matched ATAC; no feedback or protein effects; all-donor and healthy-only scores share one network fitted on all donors; empirical p floor 0.0099; healthy-only GRN activity held only for THRB among shortlisted. Heart donors include diabetes and cardiomyopathy cases. Clock validity in the proposed cultured cell types could not be confirmed. The plan is an untested proposal for a person to review.
