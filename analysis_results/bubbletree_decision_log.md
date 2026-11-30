# Bubbletree decision log

Scope: only samples 3444 and 1931 were run (as requested); the other 18 were not processed.

## Age grouping
old = age ≥ 60, young = age < 60. Ages across all 20 donors run 9–75 and cluster around 50–70, so there is no natural gap. 60 is a common cut-off for "older adult". It puts 3444 (50) in young and 1931 (68) in old.
Overlap with other variables: tissue and disease are heavily confounded with age. Heart donors are mostly ≥ 60 or diseased (diabetes, DCM). Brain donors split into MS (younger, 34–50) and healthy (mostly old, 61–68). In the two samples run here, young = brain + MS and old = heart + normal, so age is fully confounded with tissue, disease and chemistry (3' v2 vs 5' v1). With one sample per group, nothing here can be read as an age effect.

## Samples
| sample | age | tissue | cells before QC | cells after QC | QC thresholds | resolution | bubbles | status |
|---|---|---|---|---|---|---|---|---|
| 3444 | 50 | brain | 6618 | 1946 | genes≥300, counts≥500, mito<10%, genes≤5588 (99.5th pct) | 0.5 | 12 | ok |
| 1931 | 68 | heart | 8763 | 8717 | genes≥400, counts≥800, mito<5%, genes≤2719 (99.5th pct) | 0.5 | 11 | ok |

Common to both: normalize to 1e4, log1p, 2000 HVGs (seurat flavor), PCA on HVGs (30 PCs, X not scaled or subset, all genes kept), 15 neighbors, Leiden. Raw counts are in layers['counts'].

## Notes and re-runs
- Brain 3444 is mostly empty or ambient droplets (median 197 UMI). Its thresholds are looser on mito but strict on counts, and 71% of cells were removed. Heart 1931 was already clean, so only 46 cells were removed.
- Both samples were re-run once after I dropped a `filter_genes(min_cells=3)` step. It would have removed genes from X, and later cross-sample steps need all genes. The results barely changed. The first run folder was deleted.
- Resolution was 0.5 for both. I did not tune it. The trees have 11–12 bubbles, which looks reasonable.
- Unsure: in 3444, bubble C2 holds 40% of cells and has the lowest mean counts. It may be a low-quality or ambient-RNA group that survived QC. I did not check its identity, since that is outside this stage.
