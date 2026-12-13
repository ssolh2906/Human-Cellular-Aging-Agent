# Human cellular aging: pipeline report

Run `20261212_003004`, built 2026-12-12 02:31. Every result here is exploratory: few donors, age overlaps with disease, and see each stage's log for what passed multiple-testing correction.

| Stage | Results folder | Source |
|---|---|---|
| qc | `analysis_results/qc_20261212_003019` | run |
| bubbletree | `analysis_results/bubbletree_20261212_003719` | run |
| de_markers | `analysis_results/de_markers_20261212_003854` | run |
| grn | `analysis_results/grn_20261212_004623` | run |
| pseudotime | `analysis_results/pseudotime_20261212_014947` | run |
| perturbation | `analysis_results/perturbation_20261212_015939` | run |
| scgpt | `analysis_results/scgpt_20261212_021710` | run |
| validation | `analysis_results/validation_20261212_023045` | run |

## 1. QC and normalization

_Cells kept per sample._ Folder: `analysis_results/qc_20261212_003019`

![fig2_qc_cells](figures/qc_fig2_qc_cells.png)

### Decision log (`qc_decision_log.md`)

#### QC decision log (brain + heart)

| sample | age | tissue | format | cells before | cells after | doublets | genes kept | thresholds | PCs (k) | status |
|---|---|---|---|---|---|---|---|---|---|---|
| 3444 | 50 | brain | 10x 3' v2 | 6618 | 2289 | 10 | 21587 | genes>=300, mito<10%, genes in >=3 cells | 12 (15) | ok |
| 1933 | 53 | heart | 10x 5' v1 | 1744 | 1741 | 3 | 14868 | genes>=200, mito<20%, genes in >=3 cells | 13 (15) | ok |
| 1931 | 68 | heart | 10x 5' v1 | 8763 | 8745 | 18 | 16288 | genes>=200, mito<20%, genes in >=3 cells | 14 (20) | ok |
| 1932 | 58 | heart | 10x 5' v1 | 5431 | 5413 | 18 | 16617 | genes>=200, mito<20%, genes in >=3 cells | 16 (20) | ok |
| 1934 | 62 | heart | 10x 5' v1 | 3849 | 3847 | 2 | 15685 | genes>=200, mito<20%, genes in >=3 cells | 15 (15) | ok |
| 1935 | 61 | heart | 10x 5' v1 | 2798 | 2797 | 1 | 15156 | genes>=200, mito<20%, genes in >=3 cells | 13 (15) | ok |
| 1936 | 60 | heart | 10x 5' v1 | 3965 | 3960 | 5 | 15449 | genes>=200, mito<20%, genes in >=3 cells | 11 (15) | ok |
| 1939 | 27 | heart | 10x 5' v1 | 11813 | 11794 | 19 | 16751 | genes>=200, mito<20%, genes in >=3 cells | 17 (20) | ok |
| 1940 | 44 | heart | 10x 5' v1 | 3967 | 3965 | 2 | 15651 | genes>=200, mito<20%, genes in >=3 cells | 14 (15) | ok |
| 1941 | 9 | heart | 10x 5' v1 | 5337 | 5334 | 3 | 16339 | genes>=200, mito<20%, genes in >=3 cells | 15 (20) | ok |
| 1943 | 75 | heart | 10x 5' v1 | 5535 | 5530 | 5 | 16449 | genes>=200, mito<20%, genes in >=3 cells | 18 (20) | ok |
| 1945 | 39 | heart | 10x 5' v1 | 5899 | 5895 | 4 | 15955 | genes>=200, mito<20%, genes in >=3 cells | 14 (20) | ok |
| 1946 | 71 | heart | 10x 5' v1 | 8869 | 8859 | 10 | 16595 | genes>=200, mito<20%, genes in >=3 cells | 16 (20) | ok |
| 1950 | 40 | heart | 10x 5' v1 | 2899 | 2895 | 4 | 15417 | genes>=200, mito<20%, genes in >=3 cells | 17 (15) | ok |
| 3443 | 35 | brain | 10x 3' v2 | 24241 | 5877 | 2 | 22283 | genes>=300, mito<10%, genes in >=3 cells | 11 (20) | ok |
| 3447 | 34 | brain | 10x 3' v2 | 80129 | 6877 | 1 | 23530 | genes>=400, mito<10%, genes in >=3 cells | 10 (20) | ok |
| 3450 | 68 | brain | 10x 3' v2 | 74513 | 3838 | 78 | 23939 | genes>=300, mito<10%, genes in >=3 cells | 11 (15) | ok |
| 3455 | 64 | brain | 10x 3' v2 | 35988 | 5446 | 132 | 22822 | genes>=300, mito<10%, genes in >=3 cells | 12 (20) | ok |
| 3458 | 34 | brain | 10x 3' v2 | 24185 | 3745 | 27 | 23848 | genes>=300, mito<10%, genes in >=3 cells | 10 (15) | ok |
| 3460 | 61 | brain | 10x 3' v2 | 47755 | 3963 | 1 | 20740 | genes>=300, mito<10%, genes in >=3 cells | 10 (15) | ok |

##### Skipped / not done
- **Heart (13 samples) came already cell-filtered** (min ~950 counts, ~600 genes per cell, max ~10k counts, mito <5%). The cutoffs (200 genes, 20% mito) removed no cells. Only genes in <3 cells were dropped. Data were raw integer counts, so they were normalized once.
- Brain files are unfiltered raw droplets (median ~100 counts, big ambient peak). Brain cells were filtered at >=300 genes and <10% mito, chosen from the genes histograms (valley between ambient peak and nuclei tail). 3447 uses >=400 genes because its ambient shoulder is wider.
- No sample had normalized/negative values, so nothing was skipped for that reason.

##### Methods
Scrublet (`sc.pp.scrublet`, random_state=0) on filtered raw counts, predicted doublets removed. Then counts layer, normalize 1e4 + log1p, 2000 HVG (seurat flavor), PCA (50 comps, HVG mask, X unchanged), neighbors (k=15 if <5000 cells, else 20), UMAP. PCs = number of PCs with variance ratio >2x the PC 36-50 mean, clipped to 10-40; checked on elbow plots (output/qc_plots/pca_*.png).

##### Re-runs
No sample was re-run. Only first tests of 3444 and 1933 were done before the batch, with the same function. No sample had doublet rate >20%.

## 2. Clustering and young/old grouping

_Donors by age and disease, with the young/old split._ Folder: `analysis_results/bubbletree_20261212_003719`

![fig1_donors_brain](figures/bubbletree_fig1_donors_brain.png)

![fig1_donors_heart](figures/bubbletree_fig1_donors_heart.png)

### Decision log (`bubbletree_decision_log.md`)

#### Bubbletree decision log

##### Age grouping (per tissue, single age cut; age ≥ cut = old)

- **Brain (7 donors, ages 34–68): cut 50** → young 34, 34, 35 (n=3); old 50, 61, 64, 68 (n=4). Largest age gap (35→50).
- **Heart (13 donors, ages 9–75): cut 53** → young 9, 27, 39, 40, 44 (n=5); old 53–75 (n=8). Gap 44→53, keeps both groups reasonably sized (the biggest gap, 9→27, would leave 1 young donor).
- Age and disease overlap: brain young = 2/3 multiple sclerosis, old = 1/4 MS (rest healthy). Heart young = 2/5 diseased (1 diabetes, 1 DCM), old = 5/8 diseased (diabetes, DCM). Age group is partly confounded with disease; tissues were never pooled.
- Saved in `age_groups.csv`. Trees in `/app/analysis/bubbletree_20261212_003744`. QC folder used: `analysis_results/qc_20261212_003019` (no samples excluded).

##### Samples

| sample | age | tissue | age group | resolution | bubbles | largest bubble | status |
|---|---|---|---|---|---|---|---|
| Sample_3447 | 34 | brain | young | 0.6 | 13 | 26% | ok |
| Sample_3458 | 34 | brain | young | 0.4 | 11 | 23% | ok |
| Sample_3443 | 35 | brain | young | 0.4 | 8 | 27% | ok |
| Sample_3444 | 50 | brain | old | 0.6 | 10 | 28% | ok |
| Sample_3460 | 61 | brain | old | 0.6 | 11 | 30% | ok |
| Sample_3455 | 64 | brain | old | 0.6 | 13 | 23% | ok |
| Sample_3450 | 68 | brain | old | 0.4 | 11 | 32% | ok |
| Sample_1941 | 9 | heart | young | 0.4 | 9 | 26% | ok |
| Sample_1939 | 27 | heart | young | 0.4 | 11 | 30% | ok |
| Sample_1945 | 39 | heart | young | 0.4 | 11 | 29% | ok |
| Sample_1950 | 40 | heart | young | 0.4 | 14 | 26% | ok |
| Sample_1940 | 44 | heart | young | 0.4 | 11 | 22% | ok |
| Sample_1933 | 53 | heart | old | 0.4 | 10 | 30% | ok |
| Sample_1932 | 58 | heart | old | 0.4 | 13 | 32% | ok |
| Sample_1936 | 60 | heart | old | 0.4 | 11 | 28% | ok |
| Sample_1935 | 61 | heart | old | 0.4 | 11 | 22% | ok |
| Sample_1934 | 62 | heart | old | 0.4 | 10 | 24% | ok |
| Sample_1931 | 68 | heart | old | 0.4 | 9 | 21% | ok |
| Sample_1946 | 71 | heart | old | 0.6 | 12 | 23% | ok |
| Sample_1943 | 75 | heart | old | 0.4 | 15 | 17% | ok |

##### Re-runs

- No rebuild after viewing. Resolution was picked per sample automatically: first of 0.4, 0.6, 0.8, 1.0 giving 8–16 clusters with largest ≤35% of cells (0.4 for most, 0.6 for 3444, 3447, 3455, 3460, 1946).
- Tree plots viewed: 3444, 3447 (brain), 1933, 1943 (heart). Small clusters (1933 C9 = 10 cells; several of 20–60 cells) are kept as is.

## 3. Cell types and young vs old DE

_Cell type composition, volcano plots, top genes per donor._ Folder: `analysis_results/de_markers_20261212_003854`

![fig3_celltype_composition_brain](figures/de_markers_fig3_celltype_composition_brain.png)

![fig3_celltype_composition_heart](figures/de_markers_fig3_celltype_composition_heart.png)

![fig4_volcano_brain_astrocytes](figures/de_markers_fig4_volcano_brain_astrocytes.png)

![fig4_volcano_brain_neurons](figures/de_markers_fig4_volcano_brain_neurons.png)

![fig4_volcano_brain_oligodendrocyte_progenitor_cells](figures/de_markers_fig4_volcano_brain_oligodendrocyte_progenitor_cells.png)

![fig4_volcano_brain_oligodendrocytes](figures/de_markers_fig4_volcano_brain_oligodendrocytes.png)

![fig4_volcano_brain_phagocytes](figures/de_markers_fig4_volcano_brain_phagocytes.png)

![fig4_volcano_heart_cardiomyocytes](figures/de_markers_fig4_volcano_heart_cardiomyocytes.png)

![fig4_volcano_heart_endocardial_cells](figures/de_markers_fig4_volcano_heart_endocardial_cells.png)

![fig4_volcano_heart_fibroblasts](figures/de_markers_fig4_volcano_heart_fibroblasts.png)

![fig4_volcano_heart_lymphatic_cells](figures/de_markers_fig4_volcano_heart_lymphatic_cells.png)

![fig4_volcano_heart_macrophages](figures/de_markers_fig4_volcano_heart_macrophages.png)

![fig4_volcano_heart_mast_cells](figures/de_markers_fig4_volcano_heart_mast_cells.png)

![fig4_volcano_heart_neurons](figures/de_markers_fig4_volcano_heart_neurons.png)

![fig4_volcano_heart_pericytes](figures/de_markers_fig4_volcano_heart_pericytes.png)

![fig4_volcano_heart_smooth_muscle_cells](figures/de_markers_fig4_volcano_heart_smooth_muscle_cells.png)

![fig4_volcano_heart_t_cells](figures/de_markers_fig4_volcano_heart_t_cells.png)

![fig5_genes_brain_astrocytes](figures/de_markers_fig5_genes_brain_astrocytes.png)

![fig5_genes_brain_neurons](figures/de_markers_fig5_genes_brain_neurons.png)

![fig5_genes_brain_oligodendrocyte_progenitor_cells](figures/de_markers_fig5_genes_brain_oligodendrocyte_progenitor_cells.png)

![fig5_genes_brain_oligodendrocytes](figures/de_markers_fig5_genes_brain_oligodendrocytes.png)

![fig5_genes_brain_phagocytes](figures/de_markers_fig5_genes_brain_phagocytes.png)

![fig5_genes_heart_cardiomyocytes](figures/de_markers_fig5_genes_heart_cardiomyocytes.png)

![fig5_genes_heart_endocardial_cells](figures/de_markers_fig5_genes_heart_endocardial_cells.png)

![fig5_genes_heart_fibroblasts](figures/de_markers_fig5_genes_heart_fibroblasts.png)

![fig5_genes_heart_lymphatic_cells](figures/de_markers_fig5_genes_heart_lymphatic_cells.png)

![fig5_genes_heart_macrophages](figures/de_markers_fig5_genes_heart_macrophages.png)

![fig5_genes_heart_mast_cells](figures/de_markers_fig5_genes_heart_mast_cells.png)

![fig5_genes_heart_neurons](figures/de_markers_fig5_genes_heart_neurons.png)

![fig5_genes_heart_pericytes](figures/de_markers_fig5_genes_heart_pericytes.png)

![fig5_genes_heart_smooth_muscle_cells](figures/de_markers_fig5_genes_heart_smooth_muscle_cells.png)

![fig5_genes_heart_t_cells](figures/de_markers_fig5_genes_heart_t_cells.png)

### Decision log (`de_markers_decision_log.md`)

#### DE markers decision log (run 20261212_003854)

Inputs: trees `analysis/bubbletree_20261212_003744` (the folder named in the bubbletree log; also the latest run dir), processed h5ad, age groups from `analysis_results/bubbletree_20261212_003719/age_groups.csv`. All 20 samples (7 brain, 13 heart) were found; none skipped. Tissues were never pooled.

##### Cell-type labels
- Each bubble = one Leiden cluster. Marker sets from the metadata cell-type list were scored on the cluster mean of log-normalized X (z-scored over all bubbles of the tissue, mean over markers). `tree.expr` lacks several markers (e.g. SNAP25, AQP4, CD68), so I used the processed data; checked with tree plots (SYT1 in 3447, TNNT2 in 1943), which agree.
- Rules: top score >= 0.9 (b cells >= 2) and margin >= 0.3, otherwise `unknown`. Brain neurons = SYT1 >= 1.2 (clearly bimodal). Macrophage/monocyte mix is called macrophage unless monocyte wins by >= 0.5. Cardiomyocyte vs smooth muscle overlap is called cardiomyocyte. "gila cells" in the metadata = oligodendrocytes here. Heart `neurons` bubbles are small, PLP1/S100B-driven (probably glia/Schwann-like), not true neurons.
- 224 bubbles: 8 `unknown` (2 brain, 6 heart), 25 with a flag (ambiguous T/NK, mono/mac, weak margin, 1 high-MT neuron bubble, 1 low-count oligodendrocyte bubble). Flags are in `celltype_labels.csv`. The one high-MT bubble (3447 C7) was left out of pseudobulk. No bubble was re-clustered; mixed bubbles are only flagged.
- `obs['cell_type']` was written into every processed h5ad.

##### Comparisons (young vs old, donors per group)
- Pseudobulk = summed raw counts per sample x cell type; 1 sample x cell type dropped for < 20 cells (heart 1933 neurons, 10 cells). Only genes measured in all donors of a model are tested.
- Brain, all donors: astrocytes 3v4, neurons 3v4, OPC 3v4, oligodendrocytes 3v4, phagocytes 2v3.
- Heart, all donors: cardiomyocytes 5v8, endocardial 5v8, fibroblasts 5v8, macrophages 5v8, pericytes 5v8, smooth muscle 4v3, neurons 4v4, T cells 3v4, lymphatic 2v5, mast 3v3.
- Healthy only: heart cardiomyocytes, endocardial, fibroblasts, macrophages, pericytes, smooth muscle 3v3; neurons and T cells 2v2. Healthy heart donors: young 39, 40, 44; old 68, 71, 75.
- **Brain healthy-only was not possible**: only one healthy young donor (34 y; the other two young donors have MS). Brain results therefore mix age with MS (and sex: all young donors female) and cannot be checked on healthy donors.
- Skipped (fewer than 2 donors in a group): brain b cells 0v1; brain endothelial cells 1v0; brain t cells 0v1; heart adipocytes 0v3; heart adipocytes (healthy) 0v1; heart lymphatic cells (healthy) 1v2; heart mast cells (healthy) 2v1; heart monocytes 1v1; heart monocytes (healthy) 1v0; heart nk cells 1v2; heart nk cells (healthy) 1v1; brain b cells, T cells, endothelial cells.

##### Method
PyDESeq2 `~age_group`, contrast old vs young, default size factors/dispersion, BH padj. Genes with < 10 total counts dropped. Healthy-only is a separate model. No sex/disease covariate (too few donors). Significant = padj < 0.05.
Marker list (`age_markers.csv`): genes with padj < 0.05 in any model, plus genes from curated senescence/SASP/stress/OXPHOS/proteostasis panels with nominal p < 0.01 and |log2FC| > 0.5 in the all-donor model (marked in `evidence`). Categories come from a gene-function list/regex, not from the direction. Extra checks per gene: healthy-only support (same direction, p < 0.05), Spearman of log CPM vs continuous age, leave-one-donor-out sign check. `robust` = healthy support + >1 cell type + continuous age agrees + leave-one-out stable.

##### Marker counts
| tissue | direction | category | n genes | n robust | examples |
|---|---|---|---|---|---|
| brain | down | inflammation/SASP | 10 | 0 | HLA-DPA3, IFI44L, IFI16 |
| brain | down | metabolism/OXPHOS | 15 | 0 | ATP1A2, ATP5F1B, MT-ATP6 |
| brain | down | other | 4 | 0 | AC090825.1, APLP1, EEF1DP4 |
| brain | down | proteostasis | 5 | 0 | LAMP2, HSPA2, DNAJA1 |
| brain | down | senescence | 1 | 0 | GADD45A |
| brain | down | stress/dysfunction | 3 | 0 | FTL, MT1E, ZFP36 |
| brain | up | inflammation/SASP | 1 | 0 | TNFAIP6 |
| brain | up | other | 8 | 0 | ARL17B, AC103810.1, AC126544.1 |
| brain | up | stress/dysfunction | 1 | 0 | XIRP2 |
| heart | down | inflammation/SASP | 6 | 0 | TNFSF8, IL34, NFKBIA |
| heart | down | metabolism/OXPHOS | 6 | 0 | MT-ND3, HIGD1B, PPARGC1B |
| heart | down | other | 24 | 0 | SULT1C2, ANLN, NUSAP1 |
| heart | down | proteostasis | 2 | 0 | FKBP10, FKBP5 |
| heart | down | senescence | 2 | 0 | SERPINE1, GADD45B |
| heart | down | stress/dysfunction | 3 | 0 | FTL, MT2A, FTH1 |
| heart | up | inflammation/SASP | 6 | 1 | S100A9, IL1RAPL2, IL6R |
| heart | up | metabolism/OXPHOS | 2 | 0 | PDK3, CKMT2 |
| heart | up | other | 48 | 1 | C8orf34, XG, TRPC4 |
| heart | up | proteostasis | 4 | 0 | FBXO32, CRYAB, UBE2QL1 |
| heart | up | stress/dysfunction | 6 | 2 | CP, GPX3, ATF3 |

Robust (only 4, all heart, up): PRUNE2, IL6R, ATF3, JUND. No gene is robust in brain. Most brain "down" genes (mitochondrial MT-*, HLA, DNAJA1) are nominal only (adjusted p ~ 1) but point the same way in several glial cell types.

##### Cautions
- Brain top up genes (ARL17B, AC103810.1, AC126544.1, KANSL1) look like 17q21.31 inversion/genotype or sex-linked (PCDH11Y) effects, not age. Treat as artefacts.
- Heart pericyte/macrophage "up" genes ACTC1, MB, TNNC1, S100A1 are cardiomyocyte transcripts, likely ambient RNA that varies by donor. Several smooth muscle hits are driven by the 75-year-old donor (see fig5).
- Very few donors (3v3 at best). No senescence/SASP gene reached padj < 0.05. CDKN1A is nominally up (p < 0.05, padj > 0.7) in healthy-only heart cardiomyocytes, endocardial cells and fibroblasts, but not significant in all donors; B2M is nominally down in three brain glial/neuronal types. CDKN2A, IL6 and CXCL8 show nothing. Treat these as leads only.

##### Re-runs
Labeling was run three times: first scoring showed spurious B-cell/neuron calls and macrophage/monocyte, T/NK overlap, so I changed marker sets (e.g. SYT1 for brain neurons because SNAP25 is absent from brain genes) and thresholds. DE was run once per model (no re-fits).

## 4. Gene regulatory networks (SCENIC)

_Hub TF regulon activity vs age._ Folder: `analysis_results/grn_20261212_004623`

![fig6_regulon_heatmap](figures/grn_fig6_regulon_heatmap.png)

### Decision log (`grn_decision_log.md`)

#### GRN (pySCENIC) decision log, run grn_20261212_004623

Inputs: age markers from `analysis_results/de_markers_20261212_003854` (exploratory, almost none passed FDR; used as candidates). Age groups from `bubbletree_20261212_003719/age_groups.csv`. Tissues analysed separately (brain 7 donors, heart 13).

##### Cell types
Run (>=2 donors per age group with >=20 cells, and age markers): brain astrocytes, neurons, oligodendrocytes, OPCs; heart cardiomyocytes, endocardial cells, fibroblasts, macrophages, pericytes, smooth muscle cells.
Skipped: brain phagocytes (1 marker, 2 young donors), heart T cells, lymphatic, mast, neurons (few cells/donors, small), NK, adipocytes, monocytes, all `unknown`; brain B/T/endothelial (<2 donors per group).
Donors with <20 cells of a type were left out of that matrix.

##### Matrices (log-normalized X, symbols, duplicates summed, Ensembl-only symbols dropped; genes in >=10% cells + age markers (>=10 cells) + all TFs passing the filter)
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

##### Seeds, filters
SCENIC seed 0 for all (8 workers). Re-run: heart fibroblasts, seed 1 (`heart_fibroblasts_seed1`, same matrix): 112 vs 115 regulons, 95 found in both; median target-set Jaccard of shared regulons 0.27. All 9 fibroblast hub TFs were found again. Run time seed 1: 6.0 min.
Tests: Welch t-test (also Mann-Whitney in table) young vs old on donor means, Spearman vs age, BH within cell type (nothing significant after BH except 36 Spearman tests, which are mostly brain neurons). Healthy = `normal` (heart) / `healthy` (brain).
Overlap: Fisher (one-sided) of regulon targets vs age markers (up+down) of that tissue and cell type, background = genes in the matrix. Only 2 regulons pass BH (heart fibroblasts: CHD1, FOSL2; smooth muscle also 2).
Hub rule: (>=2 age markers among targets and Fisher p<0.05) OR (regulon size in top 10% of the cell type and activity changes with age, p<0.05 t-test or Spearman). `loo_stable` = Spearman sign stays when any one donor is left out.

##### Caveats
- Brain healthy-only is not possible (only 1 healthy young donor). `holds_healthy_only` set to False for brain; the brain healthy Spearman (n=4) is not meaningful. Brain age is mixed with MS and sex (young = all female, 2 of 3 MS), so the many brain neuron activity changes (45 of 97 regulons) are probably confounded; top ones are driven by the youngest donors.
- Heart healthy-only has 3 vs 3 donors, low power.
- SOX10, OLIG2 are not in the data at all (not in the raw gene list), so the oligodendrocyte check could not be done (OLIG1, ST18, QKI are in the matrix but only TCF4/NFIA-type regulons were kept; no oligodendrocyte-specific TF regulon). Other expected TFs found: TBX5, NKX2-5, MEF2C (cardiomyocytes); ERG, FLI1, GATA2 (endocardial); EBF1, GATA6, NFIA (fibroblasts); SPI1, IRF8 (macrophages); NFIA/NFIB (astrocytes); TBX18 (smooth muscle).
- Most large regulons (NFIA, FOXO3, KLF12, ZBTB20) appear in many cell types, a known GRNBoost2 feature.
- Seed stability moderate: regulon sets overlap ~85%, but target lists differ (Jaccard ~0.27).

## 5. Pseudotime (Palantir)

_Donor mean pseudotime vs age (descriptive)._ Folder: `analysis_results/pseudotime_20261212_014947`

![fig7_pseudotime_by_age_heart](figures/pseudotime_fig7_pseudotime_by_age_heart.png)

### Decision log (`pseudotime_decision_log.md`)

#### Pseudotime decision log (run pseudotime_20261212_014947)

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

#### Summary
- **Fibroblasts:** only axis with a trend: donor mean pseudotime vs age rho 0.76 (p=0.005; leave-one-out 0.71-0.81); healthy only rho 0.66 (p=0.18, n=6); Mann-Whitney p=0.07/0.10. But root stability is poor (alternative-root rho 0.11-0.29) and Palantir vs DPT rho is 0.50, so the order is fragile.
- **Cardiomyocytes, endocardial, macrophages, pericytes:** axis does not follow age (all-donor rho -0.04 to 0.12; healthy -0.14 to 0.54, none significant). **Smooth muscle:** positive (rho 0.61 all, 0.54 healthy) but not significant (p=0.17/0.30, 7 donors).
- Root stability: only cardiomyocytes is stable (rho 1.0 for all 4 alternative roots); for the others the worst alternative root gives rho between -0.44 and 0.11, i.e. unstable. Pseudotime correlates with total counts in cardiomyocytes (rho 0.49) and endocardial cells (0.38), so those axes may be partly technical.
- **Genes/regulons:** many genes and regulons have a consistent sign across donors (see tables), but because cells within a donor share a state axis this is not evidence for aging. For fibroblasts the strongest falling genes are DCN, GSN, IGFBP6, MFAP5; strongest regulons JUN (falls), KLF3 (falls), NFIB/FOXP1 (rise). Of age markers with a consistent sign, 17/27 (fibroblasts) match their age-marker direction; elsewhere matches are near chance (17/31 endocardial, 15/34 macrophages, 21/40 pericytes), except cardiomyocytes 37/49 and smooth muscle 25/30, whose axes do not clearly follow age.
- **Hub TFs (19):** fibroblasts: all 9 rise along the axis; 8/9 match the GRN direction (GATA6 is the exception: GRN says it falls), 7/9 have a consistent sign across donors and 6/9 both agree and are consistent (BCLAF1, BACH2, FOXP1, ARID5B, KLF9, ATF3); all 9 found in seed 1. Endocardial MXI1 and pericyte hubs (CHD1, STAT3, IRF2): no consistent sign, mostly disagree. Smooth muscle: 5/6 agree in direction, 2/6 with consistent sign. Non-fibroblast results are labeled "axis does not follow age" in the tables.
- **Unsure:** brain was not analysed (only one healthy young donor); flagged-cell removal changes which donors contribute cardiomyocytes/macrophages; rho tests have very few donors; and the root was age-selected, so none of this is independent evidence of an aging trajectory.

## 6. In silico TF perturbation (CellOracle)

_Hub TFs vs random TFs._ Folder: `analysis_results/perturbation_20261212_015939`

![fig8_null_heart_endocardial_cells](figures/perturbation_fig8_null_heart_endocardial_cells.png)

![fig8_null_heart_fibroblasts](figures/perturbation_fig8_null_heart_fibroblasts.png)

![fig8_null_heart_pericytes](figures/perturbation_fig8_null_heart_pericytes.png)

![fig8_null_heart_smooth_muscle_cells](figures/perturbation_fig8_null_heart_smooth_muscle_cells.png)

### Decision log (`perturbation_decision_log.md`)

#### Perturbation (CellOracle) decision log, run perturbation_20261212_015939

**Inputs (this pipeline run only).** Pseudotime `analysis_results/pseudotime_20261212_014947` (h5ad per cell type, `excluded_samples.txt` = Sample_1941, passed via `--exclude-samples`). GRN `analysis_results/grn_20261212_004623` (`hub_tfs.csv`, `regulons_<tag>.csv`). Processed files `output/processed_h5ad` (for the all-gene rebuild). Inputs were not edited.
**Age groups.** Used as recorded by pseudotime/GRN (heart young < 53 y, old >= 53 y); not reassigned. Pseudotime root unchanged. Tissues not pooled (heart only run).
**Software/settings.** CellOracle 0.18.0 (`.venv-celloracle`, Python 3.10). Base GRN: human promoter, `hg19_gimmemotifsv5_fpr2` (not cell-type specific, no ATAC). `--gene-set hubs_targets` (HVGs + hub TFs + regulon targets), 50 PCs, KNN k=30, bagging ridge alpha=10, 20 bags, 3 propagation steps, `--n-null 100`, null seed 0, 8 jobs. Pre-specified mode: KO if `up_with_age`, OE if `down_with_age`. Summary: `summarize_perturbation.py`; report figures `fig8_null_<tag>.png` via `rf.fig_perturbation_null`.

##### Cell types
| cell type | donors young/old (healthy y/o) | hubs | simulated | skipped |
|---|---|---|---|---|
| heart endocardial cells | 4/8 (3/3) | 1 | 1 (MXI1) | none |
| heart fibroblasts | 4/8 (3/3) | 9 | 7 | CHD1, GATA6: absent from base GRN |
| heart pericytes | 4/8 (3/3) | 3 | 2 (IRF2, STAT3) | CHD1: absent from base GRN |
| heart smooth muscle cells | 4/3 (3/3) | 6 | 5 | ZXDC: absent from base GRN |
Not run: heart cardiomyocytes and heart macrophages (pseudotime h5ad exists, but no hub TFs in `hub_tfs.csv`: "no hub TFs"). Brain astrocytes, neurons, OPCs (hubs exist) and oligodendrocytes: no pseudotime h5ad; pseudotime skipped brain (only one healthy young donor, so no group with >=2 healthy donors). No failures. No candidate was skipped for missing expression or missing old-model links. One run (smooth muscle) was interrupted by my own tool timeout and re-run from scratch; its log is the complete re-run.

##### Results (exploratory; each TF counted once, in its pre-specified mode)
Null percentile / empirical p of reversal cosine vs 100 random non-hub TFs (all donors | healthy only). BH across all 15 hubs in `perturbation_summary.csv`.
- SMC THRB KO: cos 0.59, 98th pct (p=0.03) | 0.59, 98th (p=0.03). MECP2 KO: 0.53, 97th (0.04) | 0.51, 96th (0.05). TCF7L2 KO: 0.56, 97th (0.04) | 0.56, 97th (0.04). NFIA KO 76th/80th; BPTF KO 38th/41st. SMC BH (all types) 0.20 / 0.10 - none significant after BH.
- Fibroblasts: all-donor cosines near zero or negative (ATF3 0.10, 92nd; BACH2 0.02; ARID5B 0.01; FOXP1 -0.05; BCLAF1 -0.16; FOSL2 -0.20; KLF9 -0.22; p >= 0.09). Healthy-only: FOSL2 0.53 (100th, p=0.01), KLF9 0.52 (99th, p=0.02), BACH2 0.38 (97th, p=0.04); FOXP1 0.30 (94th), ATF3 -0.00. All-donor and healthy-only scores disagree in sign for ATF3, FOXP1, BCLAF1, FOSL2, KLF9, so these are not robust.
- Pericytes: IRF2 OE -0.14 (24th) | -0.15 (20th); STAT3 KO -0.01 (21st) | 0.38 (99th, p=0.02), sign differs between scorings.
- Endocardial MXI1 OE: -0.47 (8th) | -0.66 (1st): predicted shift goes against young-minus-old.
- No hub has BH < 0.05 across all types (smallest 0.099).

##### Limitations
- Very few donors (12 heart donors; 3 healthy old and 3 healthy young; SMC only 3 old donors) and weak age signals; the GRN age effects were not significant after BH. Healthy-only scoring uses shifts from healthy old donors, but the network is fitted on all donors.
- Pseudotime axes for these cell types mostly do not follow age (fibroblast order fragile); the pseudotime coordinate is not an aging score. Cells cluster by donor, so signatures are mostly donor-level.
- Hubs were chosen for age-linked regulon activity and their targets were added to the gene space, so beating random TFs partly reflects selection. Null TFs not matched on expression or out-degree (both recorded in null scores). Smallest possible p ~0.01. Many tests, no multiple-testing support.
- KO and OE are near mirror images (effect correlation about -0.98 to -1.0) and are one piece of evidence, not two. Linear model; no feedback, signaling or protein effects. Generic hg19 promoter base GRN, not tissue-specific; some hubs (CHD1, GATA6, ZXDC) cannot be modelled.
- These are computational hypotheses, not evidence that any TF rejuvenates cells, and not experimental perturbations.

## 7. In silico TF perturbation (scGPT foundation model)

_The same hub TFs scored with scGPT, against CellOracle (optional stage)._ Folder: `analysis_results/scgpt_20261212_021710`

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
| heart cardiomyocytes | cuda (NVIDIA GeForce RTX 5090) | - | nan | nan of 0 | nan | nan |  |
| heart endocardial cells | cuda (NVIDIA GeForce RTX 5090) | 4/8 | 1200.0 | 1.0 of 1 | 100.0 | 226.0 |  |
| heart fibroblasts | cuda (NVIDIA GeForce RTX 5090) | 4/8 | 1200.0 | 9.0 of 9 | 100.0 | 242.0 |  |
| heart macrophages | cuda (NVIDIA GeForce RTX 5090) | - | nan | nan of 0 | nan | nan |  |
| heart pericytes | cuda (NVIDIA GeForce RTX 5090) | 4/8 | 1200.0 | 3.0 of 3 | 100.0 | 202.0 |  |
| heart smooth muscle cells | cuda (NVIDIA GeForce RTX 5090) | 4/3 | 654.0 | 6.0 of 6 | 100.0 | 135.0 |  |

##### Results (exploratory)
- 19 hub pairs scored; all-donor p<0.05: 3; p<0.10 in both scorings: 2; BH q<0.05 across all hubs: 0.
- Compared with CellOracle (`/app/analysis_results/perturbation_20261212_015939`): 15 hubs scored by both; Spearman rho of null percentiles 0.01; same cosine sign 6/15; p<0.10 in both scorings in both models: 1.

| cell type | TF | mode | scGPT p all / healthy | CellOracle p all / healthy |
|---|---|---|---|---|
| heart smooth muscle cells | THRB | knockout | 0.020 / 0.020 | 0.030 / 0.030 |
| heart smooth muscle cells | BPTF | knockout | 0.089 / 0.089 | 0.624 / 0.594 |
| heart smooth muscle cells | TCF7L2 | knockout | 0.604 / 0.436 | 0.040 / 0.040 |
| heart smooth muscle cells | MECP2 | knockout | 0.634 / 0.703 | 0.040 / 0.050 |

##### Limitations
- Zero-shot: scGPT was not fine-tuned on any perturbation data, and removing or raising one gene among ~1,200 input genes moves the embedding only a little. Benchmarks report that foundation models do not beat simple baselines at predicting perturbation effects, so this is a second, differently built model view, not stronger evidence.
- The score lives in embedding space, not gene space; it cannot say which genes would change.
- Knockout only changes cells whose input contains the TF (`frac_old_cells_with_tf`); null TFs are not matched on expression.
- Same donors, hubs and selection as CellOracle, so agreement between the two models is consistency under the same selection, not independent replication.

## 8. Candidate prioritization

_From hub TFs to bench candidates._ Folder: `analysis_results/validation_20261212_023045`

![fig9_candidates](figures/validation_fig9_candidates.png)

See [validation_plan.md](validation_plan.md).

### Decision log (`validation_decision_log.md`)

#### Validation decision log (stage 5; proposal only, no wet-lab, no new simulation)

- **Perturbation run used:** `analysis_results/perturbation_20261212_015939` (read-only; its decision log read first). GRN folder for hubs: `analysis_results/grn_20261212_004623`.
- **scGPT:** `analysis_results/scgpt_20261212_021710` (its decision log read first), passed with `--scgpt-dir`. scGPT p < 0.10 in both scorings for 2 hubs, 1 of them shortlisted. scGPT agrees with **1 of 3** shortlisted candidates (THRB; TCF7L2 and MECP2 do not). It does not change the shortlist.
- **Scope:** brain and heart. Only heart cell types were simulated; brain hubs were not (see perturbation log), so no brain candidates. No tissues pooled. Processed h5ad not used; nothing recomputed.
- **Thresholds (unchanged script defaults):** shortlist = beats the random-TF null in both all-donor and healthy-only scoring (empirical p < 0.10 both) or near miss; BH q < 0.05 for `passes_bh`. 15 simulated hub TFs, each counted once in its pre-specified mode.
- **Shortlist: 3 candidates** (all heart smooth muscle cells, all knockout / loss_of_function): THRB, TCF7L2, MECP2. All three beat the null (p 0.03-0.05); **0 pass BH** (all-donor q 0.198; healthy-only q 0.099-0.106). 0 near misses. Evidence tier: exploratory.
- **Stress-gene flags:** ATF3 and FOSL2 (heart fibroblasts), neither shortlisted. No shortlisted TF is flagged. KLF9 (fibroblasts, not shortlisted) is not flagged by the script's list; I note it only as a related KLF family member, unflagged.
- **DGIdb:** endpoint `https://dgidb.org/api/graphql`; query date 2026-12-12; cache `analysis_results/validation_cache/dgidb_cache.json` (THRB and TCF7L2 were served from the existing cache, MECP2 queried live; all succeeded, no failure). Per gene (interactions / approved drugs): THRB 109 / 28; TCF7L2 6 / 6; MECP2 4 / 4. No zeros. None of the records is a directional match for a knockout (THRB: agonists = opposite direction; TCF7L2 and MECP2: association records without direction). TFs are generally not directly druggable; CRISPRi/RNAi proposed instead (my reasoning).
- **Figure:** dot grid `fig9_candidates.png` (28 hub pairs <= 32), viewed. Counts in the figure: 28 hub pairs -> 15 simulated -> 3 with p<0.10 in both scorings -> 3 with p<0.05 in both scorings -> 0 with BH q<0.05.
- **Limitations carried over:** very few donors (12 heart; 3 healthy young / 3 healthy old; SMC 3 old donors); weak age signals, GRN age effects not significant after BH; pseudotime does not follow age and cells cluster by donor; hubs selected for age-linked activity so beating the null partly reflects selection; null TFs not matched on expression/out-degree; min p ~0.01; many tests; KO and OE mirror images (one piece of evidence); all-donor and healthy-only share one network (consistency, not replication); scGPT shares hubs/donors (not independent); linear model, generic hg19 promoter GRN, CHD1/GATA6/ZXDC not modelable; heart tissue-derived simulation vs cultured cells.
- All outputs are hypotheses for a human to review. Nothing is validated.
