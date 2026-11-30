# scBubbleTree decision log (heart only)

Run dir: `C:\Users\10120\Workspace\Human-Cellular-Aging-Agent\analysis\bubbletree_20261130_123325`. Brain samples (3443-3460) were skipped on instruction (heart only). 13 heart samples, none missing.

## Age grouping

young = age < 50 (9, 27, 39, 40, 44; n=5); old = age >= 50 (53-75; n=8). Cut sits in the natural gap between 44 and 53 and keeps both groups usable. Ages are a donor-level split, so group fractions per tree are all-or-none (each sample is wholly young or wholly old); age_group cannot differ within a tree.
Overlap: all samples are heart, 10x 5' v1. Disease is confounded with age: young = 3 normal, 1 diabetes, 1 DCM; old = 3 normal, 3 diabetes, 1 DCM, 1 DCM+diabetes. Sex is also mixed (old group 4 of 8 female; young group 1 of 5 female). Any later age effect cannot be cleanly separated from disease or sex.

## QC (same for all samples)

Keep cells with >=500 genes, <5% mito, and <= max(4000, 99.5th pct) genes; genes in >=3 cells. Counts -> normalize_total 1e4 -> log1p -> 2000 HVG (seurat) -> PCA 30 (HVG mask, X not scaled/subset) -> kNN 15 (20 PCs) -> Leiden. Raw counts in layers['counts']. The input data already looked pre-filtered (min ~600 genes, low mito, nuclei-like), so QC removed almost nothing.

| sample | age | group | disease | cells before | cells after | QC | resolution | bubbles | status |
|---|---|---|---|---|---|---|---|---|---|
| 1931 | 68 | old | normal | 8763 | 8754 | genes>=500, mito<5%, genes<=4000 | 0.5 | 11 | ok |
| 1932 | 58 | old | dilated cardiomyopathy | 5431 | 5420 | genes>=500, mito<5%, genes<=4000 | 0.5 | 13 | ok |
| 1933 | 53 | old | diabetes | 1744 | 1744 | genes>=500, mito<5%, genes<=4000 | 0.5 | 11 | ok |
| 1934 | 62 | old | diabetes | 3849 | 3849 | genes>=500, mito<5%, genes<=4000 | 0.5 | 12 | ok |
| 1935 | 61 | old | dilated cardiomyopathy, diabetes | 2798 | 2798 | genes>=500, mito<5%, genes<=4000 | 0.5 | 15 | ok |
| 1936 | 60 | old | diabetes | 3965 | 3961 | genes>=500, mito<5%, genes<=4000 | 0.5 | 10 | ok |
| 1939 | 27 | young | diabetes | 11813 | 11807 | genes>=500, mito<5%, genes<=4000 | 0.5 | 13 | ok |
| 1940 | 44 | young | normal | 3967 | 3964 | genes>=500, mito<5%, genes<=4000 | 0.5 | 13 | ok |
| 1941 | 9 | young | dilated cardiomyopathy | 5337 | 5336 | genes>=500, mito<5%, genes<=4000 | 0.5 | 12 | ok |
| 1943 | 75 | old | normal | 5535 | 5533 | genes>=500, mito<5%, genes<=4000 | 0.5 | 17 | ok |
| 1945 | 39 | young | normal | 5899 | 5896 | genes>=500, mito<5%, genes<=4000 | 0.5 | 11 | ok |
| 1946 | 71 | old | normal | 8869 | 8865 | genes>=500, mito<5%, genes<=4000 | 0.5 | 10 | ok |
| 1950 | 40 | young | normal | 2899 | 2896 | genes>=500, mito<5%, genes<=4000 | 0.5 | 15 | ok |

## Re-runs

None. Plotted trees for 1933 (smallest), 1939 (largest) and 1943 (most bubbles, 17); all looked sensible (largest bubble 14-35% of cells in every sample, 10-17 bubbles). Resolution 0.5 kept for all. Small bubbles (n<20) exist in 1933 (10, 16 cells).