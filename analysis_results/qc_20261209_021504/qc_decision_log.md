# QC decision log

| sample | age | tissue | format | cells before | cells after | doublets removed | genes kept | thresholds | PCs (neighbors) | status |
|---|---|---|---|---|---|---|---|---|---|---|
| 1931 | 68 | heart | 10x 5' v1 | 8763 | 8745 | 18 | 16288 | min_genes=0;max_mt=100%;min_cells_gene=3;cells pre-filtered; no cell filter | 15 (30) | ok |
| 1932 | 58 | heart | 10x 5' v1 | 5431 | 5413 | 18 | 16617 | min_genes=0;max_mt=100%;min_cells_gene=3;cells pre-filtered; no cell filter | 15 (30) | ok |
| 1933 | 53 | heart | 10x 5' v1 | 1744 | 1741 | 3 | 14868 | min_genes=0;max_mt=100%;min_cells_gene=3;cells pre-filtered; no cell filter | 15 (15) | ok |
| 1934 | 62 | heart | 10x 5' v1 | 3849 | 3847 | 2 | 15685 | min_genes=0;max_mt=100%;min_cells_gene=3;cells pre-filtered; no cell filter | 15 (15) | ok |
| 1935 | 61 | heart | 10x 5' v1 | 2798 | 2797 | 1 | 15156 | min_genes=0;max_mt=100%;min_cells_gene=3;cells pre-filtered; no cell filter | 15 (15) | ok |
| 1936 | 60 | heart | 10x 5' v1 | 3965 | 3960 | 5 | 15449 | min_genes=0;max_mt=100%;min_cells_gene=3;cells pre-filtered; no cell filter | 15 (15) | ok |
| 1939 | 27 | heart | 10x 5' v1 | 11813 | 11794 | 19 | 16751 | min_genes=0;max_mt=100%;min_cells_gene=3;cells pre-filtered; no cell filter | 15 (30) | ok |
| 1940 | 44 | heart | 10x 5' v1 | 3967 | 3965 | 2 | 15651 | min_genes=0;max_mt=100%;min_cells_gene=3;cells pre-filtered; no cell filter | 15 (15) | ok |
| 1941 | 9 | heart | 10x 5' v1 | 5337 | 5334 | 3 | 16339 | min_genes=0;max_mt=100%;min_cells_gene=3;cells pre-filtered; no cell filter | 15 (30) | ok |
| 1943 | 75 | heart | 10x 5' v1 | 5535 | 5530 | 5 | 16449 | min_genes=0;max_mt=100%;min_cells_gene=3;cells pre-filtered; no cell filter | 19 (30) | ok |
| 1945 | 39 | heart | 10x 5' v1 | 5899 | 5895 | 4 | 15955 | min_genes=0;max_mt=100%;min_cells_gene=3;cells pre-filtered; no cell filter | 15 (30) | ok |
| 1946 | 71 | heart | 10x 5' v1 | 8869 | 8859 | 10 | 16595 | min_genes=0;max_mt=100%;min_cells_gene=3;cells pre-filtered; no cell filter | 15 (30) | ok |
| 1950 | 40 | heart | 10x 5' v1 | 2899 | 2895 | 4 | 15417 | min_genes=0;max_mt=100%;min_cells_gene=3;cells pre-filtered; no cell filter | 18 (15) | ok |
| 3443 | 35 | brain | 10x 3' v2 | 24241 | 5877 | 2 | 22283 | min_genes=300;max_mt=10%;min_cells_gene=3 | 15 (30) | ok |
| 3444 | 50 | brain | 10x 3' v2 | 6618 | 2289 | 10 | 21587 | min_genes=300;max_mt=10%;min_cells_gene=3 | 15 (15) | ok |
| 3447 | 34 | brain | 10x 3' v2 | 80129 | 6877 | 1 | 23530 | min_genes=400;max_mt=10%;min_cells_gene=3 | 15 (30) | ok |
| 3450 | 68 | brain | 10x 3' v2 | 74513 | 3838 | 78 | 23939 | min_genes=300;max_mt=10%;min_cells_gene=3 | 15 (15) | ok |
| 3455 | 64 | brain | 10x 3' v2 | 35988 | 5446 | 132 | 22822 | min_genes=300;max_mt=10%;min_cells_gene=3 | 15 (30) | ok |
| 3458 | 34 | brain | 10x 3' v2 | 24185 | 3745 | 27 | 23848 | min_genes=300;max_mt=10%;min_cells_gene=3 | 15 (15) | ok |
| 3460 | 61 | brain | 10x 3' v2 | 47755 | 3963 | 1 | 20740 | min_genes=300;max_mt=10%;min_cells_gene=3 | 15 (15) | ok |

## Skipped steps
- Heart (13 samples): raw integer counts but already cell-filtered upstream (every cell has >=~900 UMIs, >=~400 genes, mito <~5%). No cell filter applied. Gene filter (>=3 cells) still applied. All X were integer counts, none normalized/scaled, so all were normalized once by me.
- Brain (7 samples): unfiltered, dominated by empty droplets / ambient RNA (~100 UMIs). Filtered on genes per cell >=300 (3447: >=400, because its ambient peak is broader) and mito <10%, chosen at the valley after the empty-droplet peak. No max genes/counts cut; Scrublet handles doublets.

## Method
- Scrublet (`sc.pp.scrublet`, random_state=0) on raw counts after cell filter, for all samples including pre-filtered heart. Doublet rates were 0-2.4% (<20%), so all predicted doublets were removed. Rates are low; Scrublet's automatic threshold may be conservative.
- Normalize to 1e4 + log1p; `layers['counts']` holds raw counts; X is log-normalized over all genes. 2000 HVG (seurat), PCA (50 comps, masked to HVG, random_state=0), neighbors, UMAP (random_state=0).
- PCs: elbow of log variance ratio (furthest point from the PC1-PC50 chord), minimum 15, max 40. Neighbors 15 if <5000 cells else 30.

## Re-runs
- Samples 1931 and 3444 were first run with a minimum of 10 PCs; the elbow was very sharp, so I raised the minimum to 15 to keep weaker structure and reran them and all others with the final setting.
- fig_qc_cells needs no `age` column in the summary (it merges age from donors), so I passed the summary without `age`; the CSV on disk keeps it.