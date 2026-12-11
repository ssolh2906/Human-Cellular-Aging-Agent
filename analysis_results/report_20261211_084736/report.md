# Human cellular aging: pipeline report

Run `20261211_084736`, built 2026-12-11 14:51. Every result here is exploratory: few donors, age overlaps with disease, and see each stage's log for what passed multiple-testing correction.

| Stage | Results folder | Source |
|---|---|---|
| qc | `analysis_results/qc_20261211_084749` | run |
| bubbletree | `analysis_results/bubbletree_20261211_085325` | run |
| de_markers | `analysis_results/de_markers_20261211_085439` | run |
| grn | `analysis_results/grn_20261211_085941` | run |
| pseudotime | `analysis_results/pseudotime_20261211_102340` | run |
| perturbation | `analysis_results/perturbation_20261211_103114` | run |
| scgpt | `analysis_results/scgpt_20261211_142522` | run |
| validation | `analysis_results/validation_20261211_144939` | run |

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

_Donor mean pseudotime vs age (descriptive)._ Folder: `analysis_results/pseudotime_20261211_102340`

![fig7_pseudotime_by_age_heart](figures/pseudotime_fig7_pseudotime_by_age_heart.png)

### Decision log (`pseudotime_decision_log.md`)

#### Pseudotime decision log (heart) - age-anchored coordinate, run pseudotime_20261211_102340
**Inputs.** de_markers `analysis_results/de_markers_20261211_085439` (same folder GRN used; only 26 gene hits had padj<0.05, so markers are exploratory candidates). GRN `analysis_results/grn_20261211_085941` (has hub_tfs.csv). Bubbletree `analysis_results/bubbletree_20261211_085325` (age_groups.csv). Tissue: heart only (13 samples in metadata; all one chemistry, 10x 5' v1, one study, so no chemistry batch to report).
**Young/old split (same as GRN):** cut at 53 y, young < 53, old >= 53. Healthy = `normal`: young 1940, 1945, 1950; old 1931, 1943, 1946.
**Excluded:** Sample_1941 (9 y, DCM): 18 y younger than the next donor (27 y) among adults 27-75, so it would sit alone at the young end and define the axis. Others kept. Remaining 12 donors: young 1939 (27), 1940, 1945, 1950; old 8.
**Root donor:** Sample_1939, age 27, disease **diabetes** (not healthy). The root donor is diabetic and is only 1 of 4 young donors. Root cells (medoid in multiscale diffusion space): cardiomyocytes: 1939_TWCM-11-78_CTGCCTATCCTATGTT; endocardial cells: 1939_TWCM-11-78_GCGCAGTTCTATCCCG; endothelial cells: 1939_TWCM-11-78_CATATGGCAGCTCGCA; fibroblasts: 1939_TWCM-11-78_TGGCTGGCAATGCCAT; macrophages: 1939_TWCM-11-78_GCGCCAATCCAAGTAC; neurons: 1939_TWCM-11-78_ACTGCTCGTCTAGCGC; pericytes: 1939_TWCM-11-78_TTGACTTCATCCGTGG; smooth muscle cells: 1939_TWCM-11-78_ACACTGAGTCGAACAG.
**Cell types** (GRN tag -> `obs['cell_type']`): heart_<x_y> -> "x y" (cardiomyocytes, endocardial cells, endothelial cells, fibroblasts, macrophages, neurons, pericytes, smooth muscle cells). All 8 GRN cell types were run (each has >=2 healthy donors per age group with >=20 cells and >=20 cells from the root donor). None skipped. Donors with <20 cells of a type dropped from that type. `unknown` cells and cells in bubbles flagged in `celltype_labels.csv` removed (the processed files have no `cell_type_flag` column, so the flag was taken from that file per sample x leiden bubble).
**Pooling:** per-donor cap = lower quartile of donor cell counts clipped to 200-300 (as GRN), cell sampling seed 0 (numpy default_rng(0) per type x donor); Palantir seed 0. Genes = genes present in all pooled donors (~14-15k); XIST, TSIX and chrY genes removed (2-7 genes). 2000 HVGs (scanpy seurat flavour on the pooled log X, `batch_key='sample'` only to choose genes variable across several donors; no expression correction), scaled copy -> PCA (50 comps), number of PCs from the variance curve (first PC within 30% of the median of PCs 31-50, between 10 and 40). Diffusion components 10, multiscale components as below. No donor batch correction, no new normalization. No reprogramming (Yamanaka) data exist in this set; none looked for.
| cell type | cells x HVGs | donors | cap | max/min donor | PCs | multiscale DCs | age markers in HVG | share of 30 nearest neighbours from same donor (per-donor medians) | rho all (perm p) | rho healthy (perm p) | LOO rho range | min root stability | Palantir vs DPT | rho vs total_counts / pct_mt |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| cardiomyocytes | 3495x2000 | 12 | 300 | 1.5 | 16 | 2 | 23/55 | 0.57-1.00 (median 0.84) | 0.17 (p=0.60) | -0.09 (p=0.92) | 0.01 to 0.46 | 1.00 | 0.44 | -0.06/0.06 |
| endocardial cells | 2197x2000 | 12 | 200 | 2.9 | 17 | 4 | 13/25 | 0.13-0.97 (median 0.56) | 0.06 (p=0.85) | 0.26 (p=0.66) | -0.20 to 0.25 | 1.00 | 0.75 | -0.23/-0.08 |
| endothelial cells | 3207x2000 | 11 | 300 | 1.4 | 15 | 3 | 23/46 | 0.27-0.60 (median 0.37) | 0.03 (p=0.95) | 0.43 (p=0.42) | -0.26 to 0.26 | -0.77 | 0.29 | -0.00/0.07 |
| fibroblasts | 3600x2000 | 12 | 300 | 1.0 | 16 | 6 | 34/67 | 0.27-0.93 (median 0.60) | 0.58 (p=0.05) | 0.60 (p=0.24) | 0.45 to 0.68 | 1.00 | 0.85 | 0.07/-0.00 |
| macrophages | 3596x2000 | 12 | 300 | 1.0 | 18 | 2 | 23/54 | 0.23-0.77 (median 0.47) | -0.28 (p=0.38) | -0.60 (p=0.24) | -0.40 to -0.07 | 1.00 | -0.53 | -0.05/0.24 |
| neurons | 326x2000 | 6 | 200 | 3.6 | 10 | 2 | 8/10 | 0.13-0.57 (median 0.23) | 0.89 (p=0.03) | 0.80 (p=0.33) | 0.80 to 0.90 | 0.74 | 0.76 | 0.39/0.02 |
| pericytes | 1937x2000 | 7 | 300 | 2.2 | 10 | 3 | 37/73 | 0.20-0.57 (median 0.45) | 0.32 (p=0.50) | 0.60 (p=0.35) | 0.14 to 0.60 | 1.00 | 0.19 | 0.44/0.04 |
| smooth muscle cells | 674x2000 | 5 | 200 | 2.3 | 10 | 3 | 64/99 | 0.40-0.63 (median 0.48) | 0.50 (p=0.45) | 0.20 (p=0.92) | 0.20 to 0.60 | -0.05 | 0.89 | 0.05/0.03 |

**Donor separation:** chance level for the same-donor share is about 0.08-0.17. Cardiomyocytes group almost purely by donor (median 0.90; several donors 0.97-1.0), so their pseudotime is a donor-level ordering. Endocardial, fibroblast and macrophage cells are partly donor-specific (0.2-0.97); endothelial cells, pericytes, SMC and neurons mix better but still show donor structure. Many age markers fall in the HVG set (not added on purpose; they are variable genes), so the cell-state space is not fully age-blind.
**p-values:** donor-mean Spearman, exact for n<=9 donors, 100,000 permutations (seed 0) otherwise. No reversal or reorientation was applied (`post_hoc_reversal=False`). Axis rule written before looking at results ("follows age"): all-donor rho >= 0.5 and p < 0.05, healthy rho > 0, LOO rho > 0 and root stability >= 0.9. Only fibroblasts come near (rho 0.58, p=0.052) and miss p<0.05; neurons pass rho/p but fail root stability (see below). Root donor is the youngest by design, so these are descriptive checks only.
**Root stability:** alternative roots (same donor) give rho ~1 except endothelial (one root -0.77), neurons (0.74) and SMC (one root -0.05): in those three the axis depends on the root cell. High rho in the others partly reflects that the root donor's cells form one island.
**Palantir vs DPT:** agree only partly (rho 0.19-0.89; macrophages -0.53).
**Genes/regulons:** within-donor Spearman vs pseudotime (log-normalized X, no MAGIC); 'consistent' = same sign in >=75% of donors (>=4 donors). AUCell matched only the SCENIC-sampled cells (GRN sampling differed, so 30-80% of cells; per-donor counts in `pseudotime_aucell_matched_cells.csv`); donors with <10 matched cells skipped. Regulons >=10 targets. Cell types without an age trend are labelled `axis does not follow age` in `axis_note`. Hub TF agreement uses the sign of median rho vs `direction_activity`; seed-1 check only for cardiomyocytes (others `not_tested`). Palantir gene-trend plots not made.
**Re-runs:** none; Palantir run once per type. Nothing tuned after seeing ages.

## 6. In silico TF perturbation (CellOracle)

_Hub TFs vs random TFs._ Folder: `analysis_results/perturbation_20261211_103114`

![fig8_null_heart_cardiomyocytes](figures/perturbation_fig8_null_heart_cardiomyocytes.png)

![fig8_null_heart_endocardial_cells](figures/perturbation_fig8_null_heart_endocardial_cells.png)

![fig8_null_heart_endothelial_cells](figures/perturbation_fig8_null_heart_endothelial_cells.png)

![fig8_null_heart_fibroblasts](figures/perturbation_fig8_null_heart_fibroblasts.png)

![fig8_null_heart_macrophages](figures/perturbation_fig8_null_heart_macrophages.png)

![fig8_null_heart_pericytes](figures/perturbation_fig8_null_heart_pericytes.png)

![fig8_null_heart_smooth_muscle_cells](figures/perturbation_fig8_null_heart_smooth_muscle_cells.png)

### Decision log (`perturbation_decision_log.md`)

#### Perturbation (CellOracle) decision log - heart, run perturbation_20261211_103114
**Inputs.** Pseudotime `analysis_results/pseudotime_20261211_102340` (pseudotime_heart_<type>.h5ad; excluded donor: Sample_1941, passed via --exclude-samples). GRN `analysis_results/grn_20261211_085941` (hub_tfs.csv, regulons_<tag>.csv). Tissue: heart only. Age groups as recorded by pseudotime stage (young <53 y, old >=53 y); not reassigned. Pseudotime root unchanged (Sample_1939, a diabetic donor).
**Software/model.** CellOracle 0.18.0 (.venv-celloracle), base GRN = prebuilt human promoter GRN hg19_gimmemotifsv5_fpr2 (not cell-type specific, no ATAC). Fixed runner, `--gene-set hubs_targets` (input HVGs + hub TFs + regulon targets; rebuilt HVG counts matched input, r=1.0), 50 PCs, KNN k=30, bagging ridge alpha=10 (20 bags), 3 propagation steps, 100 random non-hub null TFs (seed 0), n_jobs 8. Pre-specified mode: KO if activity up with age, OE if down. KO and OE are near-mirror images (correlation -0.97 to -1.00), so each TF counts once.
**Donors (young/old; healthy young/old).** cardiomyocytes 4/8; 3/3. endocardial 4/8; 3/3. endothelial 4/7; 3/3. fibroblasts 4/8; 3/3. macrophages 4/8; 3/3. pericytes 4/3; 3/2. smooth muscle 3/2; 2/2.
**Candidates (hubs / simulated).** cardiomyocytes 1/1 (NFIA); endocardial 1/1 (SMAD1); endothelial 1/1 (FOXP1); fibroblasts 14/12; macrophages 1/1 (ETS2); pericytes 5/4; smooth muscle 6/6. 26 hub TFs in total.
**Skipped candidates.** Fibroblasts CHD1, FHL2 and pericytes GATA6: absent from the base GRN. No TF was skipped for missing expression or missing old-group links. Neurons: skipped, no hub TFs in hub_tfs.csv (pseudotime had run neurons, 326 cells, 6 donors). No failed runs.
**Outputs.** Per-type files, perturbation_summary.csv (+3 plots), fig8_null_<tag>.png for the 7 types.
**Results (exploratory, direction scores only).** Pre-specified-mode all-donor null percentile >=95 (nominal p<=0.05): SMC TCF7L2 (KO, p=0.01), fibroblast KLF9 (OE, 0.02), pericyte FOS (KO, 0.02) and BHLHE40 (KO, 0.02), fibroblast WT1 (KO, 0.04), SMC ELF1 (0.05), cardiomyocyte NFIA (OE, 0.05). Within-type BH is <0.05 only for pericyte FOS/BHLHE40 and cardiomyocyte NFIA (borderline, 0.05; single hub), SMC TCF7L2 0.06. Healthy-only percentiles agree for SMC TCF7L2/ELF1/THRB and NFIA (cardiomyocytes) but not for pericyte FOS/BHLHE40 (percentile 37/60) nor fibroblast KLF9 (cosine negative) or WT1 (87). Fibroblast FOSL2 is high only in healthy-only scoring. Pericyte FOS is a known disease-driven regulon in this data (GRN log).
**Limitations.** Very few donors (2-8 per group; SMC old n=2, pericyte old n=3); no regulon passed FDR for age activity; pseudotime axes mostly do not follow age and are donor-structured (cardiomyocytes nearly donor-level); hubs were selected for age-associated activity and their targets added to the gene space, so beating random TFs is partly selection; null TFs not matched on expression/out-degree (recorded in null scores); the healthy-only score still uses a network fitted on all donors; linear model, no feedback/protein effects; hg19 non-specific base GRN. Many tests (26 hubs), few passing at nominal level. These are computational hypotheses, not evidence of rejuvenation; no experimental validation.

## 7. In silico TF perturbation (scGPT foundation model)

_The same hub TFs scored with scGPT, against CellOracle (optional stage)._ Folder: `analysis_results/scgpt_20261211_142522`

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
| heart cardiomyocytes | cuda (NVIDIA GeForce RTX 5090) | 4/8 | 1200.0 | 1.0 of 1 | 100.0 | 257.0 |  |
| heart endocardial cells | cuda (NVIDIA GeForce RTX 5090) | 4/8 | 1170.0 | 1.0 of 1 | 100.0 | 251.0 |  |
| heart endothelial cells | cuda (NVIDIA GeForce RTX 5090) | 4/7 | 1100.0 | 1.0 of 1 | 100.0 | 201.0 |  |
| heart fibroblasts | cuda (NVIDIA GeForce RTX 5090) | 4/8 | 1200.0 | 14.0 of 14 | 100.0 | 256.0 |  |
| heart macrophages | cuda (NVIDIA GeForce RTX 5090) | 4/8 | 1200.0 | 1.0 of 1 | 100.0 | 232.0 |  |
| heart neurons | cuda (NVIDIA GeForce RTX 5090) | - | nan | nan of 0 | nan | nan |  |
| heart pericytes | cuda (NVIDIA GeForce RTX 5090) | 4/3 | 700.0 | 5.0 of 5 | 100.0 | 134.0 |  |
| heart smooth muscle cells | cuda (NVIDIA GeForce RTX 5090) | 3/2 | 486.0 | 6.0 of 6 | 100.0 | 113.0 |  |

##### Results (exploratory)
- 29 hub pairs scored; all-donor p<0.05: 4; p<0.10 in both scorings: 3; BH q<0.05 across all hubs: 0.
- Compared with CellOracle (`/app/analysis_results/perturbation_20261211_103114`): 26 hubs scored by both; Spearman rho of null percentiles -0.01; same cosine sign 14/26; p<0.10 in both scorings in both models: 1.

| cell type | TF | mode | scGPT p all / healthy | CellOracle p all / healthy |
|---|---|---|---|---|
| heart smooth muscle cells | THRB | knockout | 0.069 / 0.020 | 0.059 / 0.050 |
| heart pericytes | CREB3L2 | knockout | 0.010 / 0.061 | 0.069 / 0.178 |
| heart pericytes | BHLHE40 | knockout | 0.059 / 0.082 | 0.020 / 0.406 |
| heart smooth muscle cells | ELF1 | knockout | 0.158 / 0.050 | 0.050 / 0.050 |
| heart cardiomyocytes | NFIA | overexpression | 0.277 / 0.228 | 0.050 / 0.050 |
| heart smooth muscle cells | TCF7L2 | knockout | 0.545 / 0.317 | 0.010 / 0.020 |

##### Limitations
- Zero-shot: scGPT was not fine-tuned on any perturbation data, and removing or raising one gene among ~1,200 input genes moves the embedding only a little. Benchmarks report that foundation models do not beat simple baselines at predicting perturbation effects, so this is a second, differently built model view, not stronger evidence.
- The score lives in embedding space, not gene space; it cannot say which genes would change.
- Knockout only changes cells whose input contains the TF (`frac_old_cells_with_tf`); null TFs are not matched on expression.
- Same donors, hubs and selection as CellOracle, so agreement between the two models is consistency under the same selection, not independent replication.

## 8. Candidate prioritization

_From hub TFs to bench candidates._ Folder: `analysis_results/validation_20261211_144939`

![fig9_candidates](figures/validation_fig9_candidates.png)

See [validation_plan.md](validation_plan.md).

### Decision log (`validation_decision_log.md`)

#### Validation (Step 5) decision log - heart, run validation_20261211_144939
All outputs are an untested computational proposal; nothing is validated.

**Inputs.** Perturbation run read (read-only, never written): `analysis_results/perturbation_20261211_103114` (its `perturbation_decision_log.md` read first). scGPT folder used: `analysis_results/scgpt_20261211_142522` (its decision log read; passed with `--scgpt-dir`). Tissue: heart only. No processed h5ad, CellOracle, SCENIC, Palantir or scores were re-run or recomputed.

**Thresholds (script defaults, unchanged).** alpha 0.05, near-miss 0.10. beats_null_both = empirical p < 0.05 in both all-donor and healthy-only scoring; near_miss = both p < 0.10 otherwise; passes_bh = BH q < 0.05 in both scorings. Pre-specified mode only, each TF once per cell type.

**Result.** 26 simulated hubs (29 hub pairs, 3 absent from the base GRN: fibroblast CHD1, FHL2, pericyte GATA6). Shortlisted 4: SMC TCF7L2 (KO), SMC ELF1 (KO), cardiomyocyte NFIA (OE) beat the null in both scorings (p<0.05); SMC THRB (KO) is a near miss (p 0.059 / 0.050). **0 pass BH.** SMC NFIA (KO) is rank 5, not shortlisted.

**scGPT.** 3 hubs have scGPT p<0.10 in both scorings; **1 of the 4 shortlisted agrees** (THRB). TCF7L2 and NFIA do not (scGPT p 0.54/0.32 and 0.28/0.23); ELF1 only in healthy-only (0.158/0.050). scGPT did not change the shortlist; it shares donors, hubs and selection with CellOracle, so agreement is consistency, not replication. Across 26 hubs the two models' null percentiles are uncorrelated (rho -0.01).

**DGIdb.** Endpoint `https://dgidb.org/api/graphql`; the query worked (no failure). Cache `analysis_results/validation_cache/dgidb_cache.json`. Query dates in `dgidb_summary.csv`: TCF7L2 and ELF1 queried 2026-12-11 (this run); NFIA and THRB were answered from the existing cache (queried 2026-12-09 and 2026-12-10).
| gene | interactions | approved drugs | note |
|---|---|---|---|
| TCF7L2 | 6 | 6 | all ClinPGx, no interaction type or direction; not direct inhibitors as far as recorded |
| ELF1 | 0 | 0 | expected for a TF |
| NFIA | 0 | 0 | expected for a TF |
| THRB | 109 | 28 | approved drugs with a type are agonists (opposite of the predicted knockout); only inhibitory record is NH-3 (not approved) |
No candidate has an approved drug whose direction matches the predicted perturbation. Empty results for TFs are not evidence of undruggability.

**Stress genes.** No shortlisted candidate is flagged. Flagged hubs (all not shortlisted): pericyte FOS (KO; all-donor p 0.02, healthy p 0.63, and FOS is a known disease-driven regulon in this data), fibroblast FOS (OE), ATF3, FOSL2 (high only in healthy-only scoring). They may reflect dissection/handling artifacts and were not dropped silently: they are listed in the candidate table.

**Figure.** Dot grid `fig9_candidates.png` drawn (29 hub pairs <= 32). Note: `rf.fig_candidate_grid` merges on cell type names; this single-tissue run's hub table uses "cardiomyocytes" but the candidate table uses "heart cardiomyocytes", so the first draw showed 0 simulated. I passed an in-memory copy of the candidate table with the leading "heart " removed (the saved `candidate_table.csv` and the figure function are unchanged). The final figure shows 29 / 26 / 4 / 3 / 0.

**Limitations carried over.** Very few donors (2-8 per group; SMC 3 young / 2 old, pericyte old n=3, cardiomyocytes 4/8); no regulon passed FDR for age activity; pseudotime axes mostly do not follow age and are donor-structured (cardiomyocytes nearly donor-level); hubs were selected for age-associated activity so beating random TFs is partly selection; null TFs not matched on expression/out-degree; healthy-only scoring uses a network fitted on all donors (consistency, not replication); linear model with no feedback or protein effects; non-cell-type-specific hg19 promoter base GRN; 26 hubs tested and none survive BH. Several donors have diabetes or cardiomyopathy. Clock validation in the proposed cell types could not be confirmed; delivery and cell-model advice in the plan is my own reasoning.
