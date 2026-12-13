# QC decision log (brain + heart)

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

## Skipped / not done
- **Heart (13 samples) came already cell-filtered** (min ~950 counts, ~600 genes per cell, max ~10k counts, mito <5%). The cutoffs (200 genes, 20% mito) removed no cells. Only genes in <3 cells were dropped. Data were raw integer counts, so they were normalized once.
- Brain files are unfiltered raw droplets (median ~100 counts, big ambient peak). Brain cells were filtered at >=300 genes and <10% mito, chosen from the genes histograms (valley between ambient peak and nuclei tail). 3447 uses >=400 genes because its ambient shoulder is wider.
- No sample had normalized/negative values, so nothing was skipped for that reason.

## Methods
Scrublet (`sc.pp.scrublet`, random_state=0) on filtered raw counts, predicted doublets removed. Then counts layer, normalize 1e4 + log1p, 2000 HVG (seurat flavor), PCA (50 comps, HVG mask, X unchanged), neighbors (k=15 if <5000 cells, else 20), UMAP. PCs = number of PCs with variance ratio >2x the PC 36-50 mean, clipped to 10-40; checked on elbow plots (output/qc_plots/pca_*.png).

## Re-runs
No sample was re-run. Only first tests of 3444 and 1933 were done before the batch, with the same function. No sample had doublet rate >20%.
