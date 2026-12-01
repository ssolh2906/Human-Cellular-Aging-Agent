# DE markers, heart (decision log)

**Input**: run_dir `C:\Users\10120\Workspace\Human-Cellular-Aging-Agent\analysis\bubbletree_20261130_123859`; 13 heart samples (1931-1946, 1950), all trees and processed files present. Brain (Sample_3444) skipped. Ages 9-75, 5 young (<50) vs 8 old (>=50); healthy = 39,40,44 vs 68,71,75.

**Bubble labels**: marker-set score per bubble (mean pooled z of mean expression from tree.expr, 4-6 markers per type, 15 types from the metadata). Best set kept if score>=1.0 and margin over the 2nd >=0.2; else `unknown`. Monocytes merged into macrophages and NK into T (`t/nk cells`) because the tree cannot separate them. Added `endothelial cells` (not in metadata, clearly present). 159 bubbles: 6 unknown, 15 flagged weak or low-quality (still used). Unknown bubbles excluded from pseudobulk. Bubble = leiden cluster. Some bubbles may mix types (e.g. endothelial vs endocardial, fibroblast vs pericyte); not re-clustered. Genes B2M, HLA-*, RGS5, MYH11, MS4A7, CD79A, LEP are absent from the data (not testable). The old `obs['cell_type']` in the processed files was overwritten.

**Pseudobulk**: summed raw counts per sample x cell type; 8 sample x cell type pairs dropped (<20 cells).

**Comparisons run (young vs old donors, all / healthy-only)**:
- cardiomyocytes: all 5 vs 8; healthy 3 vs 3
- endocardial cells: all 5 vs 8; healthy 3 vs 3
- endothelial cells: all 5 vs 8; healthy 3 vs 3
- fibroblasts: all 5 vs 8; healthy 3 vs 3
- lymphatic cells: all 3 vs 5; healthy skipped (<2 donors in a group)
- macrophages: all 5 vs 8; healthy 3 vs 3
- mast cells: all 3 vs 3; healthy skipped (<2 donors in a group)
- neurons: all 4 vs 5; healthy 2 vs 3
- pericytes: all 5 vs 8; healthy 3 vs 3
- smooth muscle cells: all 4 vs 4; healthy 3 vs 2
- t/nk cells: all 5 vs 6; healthy 3 vs 3
- Skipped: adipocytes (no young donor with >=20 cells), b cells (1 donor).

**Method**: PyDESeq2 not installed. CPM -> log2(x+1) -> Student t-test across donors (old vs young), BH FDR per cell type. Genes need >=10 counts in >=3 donors. Also Spearman of log-CPM vs age (continuous). No covariates (sex, disease not modelled in the all-donor run, so disease confounds it).

**Result**: almost nothing passes FDR (1 gene at FDR<0.1 in macrophages all-donor; healthy: 1 in macrophages, 3 in neurons). Nominal p<0.01 counts are no higher than chance. A label-permutation check in fibroblasts gave 20-206 'candidate' genes under shuffled ages vs 63 observed, so candidates are exploratory, not validated.
`age_markers.csv`: tier A = p<0.05 in both all-donor and healthy comparisons, same sign, |Spearman|>=0.5 in >=2 cell types; tier B = healthy-only p<0.05 in >=3 cell types with same direction in all donors. `shared_and_robust` also needs leave-one-donor-out sign consistency >=0.8. mtDNA OXPHOS genes (MT-ND1, MT-CYB, MT-CO1/2...) are lower in healthy old in 3-6 cell types but not in all donors (young diabetic/DCM donors 9, 27 are also low), so not robust.

**Re-runs**: marker sets and thresholds revised once after the first pass (missing genes, DES/ACTA2 pulled cardiomyocytes into smooth muscle, spurious B cells, monocyte/macrophage and T/NK ties). Permutation null check added. Donor-level plot: `donor_points_top_genes.png`.
