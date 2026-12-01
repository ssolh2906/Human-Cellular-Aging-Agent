# Bubbletree decision log (heart only)
run_dir: `C:\Users\10120\Workspace\Human-Cellular-Aging-Agent\analysis\bubbletree_20261130_123859`

## Age grouping
young = age < 50 (9, 27, 39, 40, 44; n=5); old = age >= 50 (53, 58, 60, 61, 62, 68, 71, 75; n=8). Cut sits in the natural gap between 44 and 53; all donors are adults except one child (9). Ages are 9–75, so "young" is mostly middle-aged, not truly young.
Overlap with confounders: young group = 3 normal, 1 diabetes, 1 DCM; old group = 3 normal (68, 71, 75), 3 diabetes-only, 1 DCM, 1 DCM+diabetes. So old donors are more often diseased (5/8 vs 2/5). Sex is mixed. All are heart, 10x 5' v1, so no tissue/chemistry confounding within this set. Each tree has a single age_group (one donor = one group), so the age fraction per bubble is 0 or 1 within a tree; it only becomes informative across trees.
Brain samples (3443–3460) were skipped on request.

## Samples
| sample | age | tissue | disease | cells before | cells after | QC thresholds | resolution | bubbles | status |
|---|---|---|---|---|---|---|---|---|---|
| 1931 | 68 (old) | heart | normal | 8763 | 8683 | genes≥300, counts≥500, mt<5%, genes≤2719, counts≤8452 | 0.5 | 11 | ok |
| 1932 | 58 (old) | heart | dilated cardiomyopathy | 5431 | 5371 | genes≥300, counts≥500, mt<5%, genes≤3008, counts≤9170 | 0.5 | 15 | ok |
| 1933 | 53 (old) | heart | diabetes | 1744 | 1730 | genes≥300, counts≥500, mt<5%, genes≤2950, counts≤9004 | 0.5 | 12 | ok |
| 1934 | 62 (old) | heart | diabetes | 3849 | 3816 | genes≥300, counts≥500, mt<5%, genes≤3109, counts≤9155 | 0.5 | 11 | ok |
| 1935 | 61 (old) | heart | dilated cardiomyopathy, diabetes | 2798 | 2781 | genes≥300, counts≥500, mt<5%, genes≤2826, counts≤8528 | 0.5 | 13 | ok |
| 1936 | 60 (old) | heart | diabetes | 3965 | 3936 | genes≥300, counts≥500, mt<5%, genes≤2824, counts≤8433 | 0.5 | 9 | ok |
| 1939 | 27 (young) | heart | diabetes | 11813 | 11691 | genes≥300, counts≥500, mt<5%, genes≤3292, counts≤9286 | 0.5 | 12 | ok |
| 1940 | 44 (young) | heart | normal | 3967 | 3928 | genes≥300, counts≥500, mt<5%, genes≤3229, counts≤9248 | 0.5 | 14 | ok |
| 1941 | 9 (young) | heart | dilated cardiomyopathy | 5337 | 5290 | genes≥300, counts≥500, mt<5%, genes≤2980, counts≤8759 | 0.5 | 11 | ok |
| 1943 | 75 (old) | heart | normal | 5535 | 5487 | genes≥300, counts≥500, mt<5%, genes≤3503, counts≤8999 | 0.5 | 17 | ok |
| 1945 | 39 (young) | heart | normal | 5899 | 5842 | genes≥300, counts≥500, mt<5%, genes≤3180, counts≤9298 | 0.5 | 11 | ok |
| 1946 | 71 (old) | heart | normal | 8869 | 8778 | genes≥300, counts≥500, mt<5%, genes≤3248, counts≤9247 | 0.5 | 10 | ok |
| 1950 | 40 (young) | heart | normal | 2899 | 2870 | genes≥300, counts≥500, mt<5%, genes≤3060, counts≤9252 | 0.5 | 13 | ok |

Pipeline: QC filter, normalize_total 1e4, log1p, 2000 HVG (seurat), PCA 30 comps on HVGs, 15 neighbors, Leiden. X is log-normalized over all genes (no gene filter, no scaling); raw counts in layers['counts'].
Thresholds were uniform because all heart samples look alike (nuclei-like data, mito fraction ~0.3%, median ~1.1k genes); the upper cutoffs are the 99.5th percentile per sample.

## Re-runs
- The first 3 samples (1931, 1933, 1939) were re-run once: the first version dropped genes detected in <3 cells, which would break later cross-tree gene comparisons. Re-run keeps all genes.
- Resolution 0.5 gave 9–17 bubbles with the largest bubble holding 17–36% of cells in every sample, so no resolution changes were needed. Plots checked: 1943 (most bubbles) and 1936 (fewest, largest bubble 36%); both look sensible. Other plots were not viewed.
