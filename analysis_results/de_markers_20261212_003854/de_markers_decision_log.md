# DE markers decision log (run 20261212_003854)

Inputs: trees `analysis/bubbletree_20261212_003744` (the folder named in the bubbletree log; also the latest run dir), processed h5ad, age groups from `analysis_results/bubbletree_20261212_003719/age_groups.csv`. All 20 samples (7 brain, 13 heart) were found; none skipped. Tissues were never pooled.

## Cell-type labels
- Each bubble = one Leiden cluster. Marker sets from the metadata cell-type list were scored on the cluster mean of log-normalized X (z-scored over all bubbles of the tissue, mean over markers). `tree.expr` lacks several markers (e.g. SNAP25, AQP4, CD68), so I used the processed data; checked with tree plots (SYT1 in 3447, TNNT2 in 1943), which agree.
- Rules: top score >= 0.9 (b cells >= 2) and margin >= 0.3, otherwise `unknown`. Brain neurons = SYT1 >= 1.2 (clearly bimodal). Macrophage/monocyte mix is called macrophage unless monocyte wins by >= 0.5. Cardiomyocyte vs smooth muscle overlap is called cardiomyocyte. "gila cells" in the metadata = oligodendrocytes here. Heart `neurons` bubbles are small, PLP1/S100B-driven (probably glia/Schwann-like), not true neurons.
- 224 bubbles: 8 `unknown` (2 brain, 6 heart), 25 with a flag (ambiguous T/NK, mono/mac, weak margin, 1 high-MT neuron bubble, 1 low-count oligodendrocyte bubble). Flags are in `celltype_labels.csv`. The one high-MT bubble (3447 C7) was left out of pseudobulk. No bubble was re-clustered; mixed bubbles are only flagged.
- `obs['cell_type']` was written into every processed h5ad.

## Comparisons (young vs old, donors per group)
- Pseudobulk = summed raw counts per sample x cell type; 1 sample x cell type dropped for < 20 cells (heart 1933 neurons, 10 cells). Only genes measured in all donors of a model are tested.
- Brain, all donors: astrocytes 3v4, neurons 3v4, OPC 3v4, oligodendrocytes 3v4, phagocytes 2v3.
- Heart, all donors: cardiomyocytes 5v8, endocardial 5v8, fibroblasts 5v8, macrophages 5v8, pericytes 5v8, smooth muscle 4v3, neurons 4v4, T cells 3v4, lymphatic 2v5, mast 3v3.
- Healthy only: heart cardiomyocytes, endocardial, fibroblasts, macrophages, pericytes, smooth muscle 3v3; neurons and T cells 2v2. Healthy heart donors: young 39, 40, 44; old 68, 71, 75.
- **Brain healthy-only was not possible**: only one healthy young donor (34 y; the other two young donors have MS). Brain results therefore mix age with MS (and sex: all young donors female) and cannot be checked on healthy donors.
- Skipped (fewer than 2 donors in a group): brain b cells 0v1; brain endothelial cells 1v0; brain t cells 0v1; heart adipocytes 0v3; heart adipocytes (healthy) 0v1; heart lymphatic cells (healthy) 1v2; heart mast cells (healthy) 2v1; heart monocytes 1v1; heart monocytes (healthy) 1v0; heart nk cells 1v2; heart nk cells (healthy) 1v1; brain b cells, T cells, endothelial cells.

## Method
PyDESeq2 `~age_group`, contrast old vs young, default size factors/dispersion, BH padj. Genes with < 10 total counts dropped. Healthy-only is a separate model. No sex/disease covariate (too few donors). Significant = padj < 0.05.
Marker list (`age_markers.csv`): genes with padj < 0.05 in any model, plus genes from curated senescence/SASP/stress/OXPHOS/proteostasis panels with nominal p < 0.01 and |log2FC| > 0.5 in the all-donor model (marked in `evidence`). Categories come from a gene-function list/regex, not from the direction. Extra checks per gene: healthy-only support (same direction, p < 0.05), Spearman of log CPM vs continuous age, leave-one-donor-out sign check. `robust` = healthy support + >1 cell type + continuous age agrees + leave-one-out stable.

## Marker counts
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

## Cautions
- Brain top up genes (ARL17B, AC103810.1, AC126544.1, KANSL1) look like 17q21.31 inversion/genotype or sex-linked (PCDH11Y) effects, not age. Treat as artefacts.
- Heart pericyte/macrophage "up" genes ACTC1, MB, TNNC1, S100A1 are cardiomyocyte transcripts, likely ambient RNA that varies by donor. Several smooth muscle hits are driven by the 75-year-old donor (see fig5).
- Very few donors (3v3 at best). No senescence/SASP gene reached padj < 0.05. CDKN1A is nominally up (p < 0.05, padj > 0.7) in healthy-only heart cardiomyocytes, endocardial cells and fibroblasts, but not significant in all donors; B2M is nominally down in three brain glial/neuronal types. CDKN2A, IL6 and CXCL8 show nothing. Treat these as leads only.

## Re-runs
Labeling was run three times: first scoring showed spurious B-cell/neuron calls and macrophage/monocyte, T/NK overlap, so I changed marker sets (e.g. SYT1 for brain neurons because SNAP25 is absent from brain genes) and thresholds. DE was run once per model (no re-fits).
