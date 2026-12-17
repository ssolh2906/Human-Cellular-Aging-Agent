# DE markers decision log (heart)
Trees: analysis/bubbletree_20261211_085335 (from bubbletree log of run 20261211_085325); processed data from output/processed_h5ad. 13 heart donors, all trees and files present.

## Cell-type labels
Per bubble, mean log-norm expression of marker sets (14 types from metadata, `celltype_labels.csv`) was scaled per gene (0-1, pooled over all bubbles, floor 0.5), averaged per set; best set wins. Unknown if score <0.3 or margin to the 2nd <0.05. Viewed a tree coloured by TNNT2 as a check.
Result: 159 bubbles, 6 `unknown` (small cardiomyocyte/SMC-like or monocyte/macrophage mixes), 28 flagged (16 low mean counts, 7 low-confidence/possibly mixed incl. some of the unknown).
Vascular endothelium was split into `endocardial cells` (NPR3/SMOC1 high) and `endothelial cells` (pan-endothelial only; not in the metadata list). No B cells found (CD79A/MS4A1 absent). RGS5 and MYH11 are not in the data. Neither pericyte vs SMC nor macrophage vs monocyte is a clean split. `cell_type` was written to obs of all 13 processed files.

## Comparisons (pseudobulk, donors per group young/old; all | healthy)
cardiomyocytes, endocardial, endothelial, fibroblasts, macrophages, pericytes: 5/8 | 3/3. smooth muscle: 4/2 | 3/2. neurons: 4/4 | 2/2. lymphatic: 3/5 | skipped (1/2). mast cells: 3/3 | skipped (2/1). t cells: 3/3 | skipped (1/2). nk cells: 2/3 | skipped (2/1). 
Skipped entirely: adipocytes (0 young donors), monocytes (1 per group), unknown. 4 sample x cell type pieces dropped for <20 cells (SMC 1933, neurons 1933/1935/1940).
Healthy donors: young 1940, 1945, 1950 (39-44); old 1931, 1943, 1946 (68-75). Non-healthy: diabetes/DCM, mostly old (6 of 7), so age and disease are partly confounded in the all-donor model. Sex is also unbalanced (old 5F/3M, young 1F/4M).

## Method
Summed `layers['counts']` per sample x cell type, genes with <10 total counts dropped, PyDESeq2 `~age_group`, contrast old vs young, BH padj. Healthy-only is a separate model. Genes missing in a sample's filtered matrix were counted as 0 (gene sets differ per sample). No fallback test.
Marker list = padj<0.1 in the all or healthy model, OR (p<0.01 and |log2FC|>0.5 in all donors, same direction and p<0.05 in healthy). Direction = sign of all-donor LFC. XIST/KDM5D and unmapped ENSG IDs removed (sex / no symbol). "Holds healthy" = same sign and healthy p<0.05. Continuous check: Spearman of donor CPM vs age (|rho|>=0.5, same direction). `robust` = holds healthy + >=2 cell types + continuous OK + not single-donor-driven (top donor >60% of the higher group's CPM).

## Markers (381 gene x direction rows; 22 robust)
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

## Re-runs / checks
First labelling used z-scored marker means; it called endothelial bubbles "b cells" (sparse CD79B/CD19 noise), so I redid it with the scaled score and NaN->0. Single-donor check on top-6 genes per cell type: RELN (endocardial, one donor 83%), small cell types (nk, t, mast, SMC) are driven by 1-2 donors; sex genes in nk cells. Flagged in `age_markers.csv` (`single_donor_driven`).
