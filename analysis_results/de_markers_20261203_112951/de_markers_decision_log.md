# DE markers decision log (heart)

Run dir (trees): C:\Users\heath\Workspace\CS223\Human-Cellular-Aging-Agent\analysis\bubbletree_20261203_112805
Heart only: 13 samples (1931-1950); 7 brain samples skipped. No heart tree or processed file was missing.

## Labeling
- Each bubble (= leiden cluster; cell counts checked against the processed file) scored with marker sets per cell type (see celltype_labels.csv). Marker z-scores pooled over all heart bubbles, clipped at 5, then averaged per set.
- Label = best set if score >= 0.5 and lead over the second set >= 0.3, else `unknown`. Names are the same across samples.
- 178 bubbles: 6 `unknown`; 14 flagged in total (6 unknown, 6 tiny <20 cells, a few low counts). Labels were also copied to obs['cell_type'] and obs['cell_type_flag'] in the processed files.
- Limits: PTPRC, CD79A, MYH11, RGS5 are absent from the data, so there are no B cell labels. Endocardial vs endothelial rests on a few genes (NPR3, SMOC1, NRG1). Macrophage vs monocyte is blurry. The "neurons" label is really glia/Schwann markers (PLP1, S100B, SOX10). Several T/NK bubbles are mixed. No bubble was re-clustered.

## Pseudobulk and comparisons
- Pseudobulk is the sum of raw counts per sample x cell type. 6 sample x cell type groups were dropped for <20 cells (lymphatic 1, mast 2, neurons 2, T 1). `unknown` was not tested.
- Age groups follow the bubbletree stage (young = 9, 27, 39, 40, 44; old = 53-75).
- All-donor comparison, donors young/old: cardiomyocytes, endocardial, endothelial, fibroblasts, macrophages, pericytes 5/8; neurons 5/5 (young/old) ; SMC 4/5; lymphatic 3/5; mast 3/3; T 3/3; NK 2/3.
- Healthy-only (39, 40, 44 vs 68, 71, 75): 3/3 for cardiomyocytes, endocardial, endothelial, fibroblasts, macrophages, neurons, pericytes, SMC. Healthy-only was skipped for lymphatic, mast, NK and T cells (<2 healthy donors in a group).
- Skipped entirely: adipocytes (1 young donor), monocytes (1 old donor).

## Method
- PyDESeq2 is not installed. Used CPM, log2(CPM+1), Welch t-test across donors, Benjamini-Hochberg per comparison. log2FC = mean log2CPM difference (old - young).
- Genes kept: >=10 total counts and mean CPM >=1 in either group.
- Continuous age check: Spearman rho of log2CPM vs age (all donors in the comparison); p-value from the t approximation.
- Candidate = nominal p<0.05, |log2FC|>=0.5, Spearman same sign with p<0.05. Holds on healthy = same sign with healthy p<0.05. Robust = candidate in >=2 cell types, holds on healthy in >=1, not Y/XIST.
- No gene passes BH FDR<0.05 in any comparison. All lists are exploratory (nominal p). Candidates are only slightly more numerous than expected by chance.

## Checks / re-runs
- Labeling re-run twice: first ACTA2/DES in the SMC set pulled a cardiomyocyte bubble (1931:8) to SMC, so it was dropped. An outlier CNN1 value then still did it, so z was clipped; clipping at 3 merged T/NK, so it was set to 5.
- Leave-one-donor-out on robust genes: no sign flips. PTCHD4 and TPD52 are zero in several donors (low expression caveat). In SMC, MCM3AP-AS1 is zero in all young donors.
- Disease confounding: young group includes diabetes/DCM donors (9, 27); old group mostly diseased except 3 healthy. Y-linked genes (e.g. RPS4Y1) flagged as sex-linked, not robust.
- Plot: top_genes_donor_level.png (donor-level points; colour = disease, shape = sex).
