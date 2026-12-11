# QC decision log (brain + heart)

| sample | age | tissue | format | cells before | cells after | doublets | genes kept | thresholds (min genes / min counts / max mito %) | PCs (k) | status |
|---|---|---|---|---|---|---|---|---|---|---|
| Sample_1931 | 68 | heart | 10x 5' v1 | 8763 | 8745 | 18 | 16288 | 300 / 500 / 10.0 | 15 (20) | ok |
| Sample_3444 | 50 | brain | 10x 3' v2 | 6618 | 2289 | 10 | 21587 | 300 / 0 / 10.0 | 15 (15) | ok |
| Sample_1932 | 58 | heart | 10x 5' v1 | 5431 | 5413 | 18 | 16617 | 300 / 500 / 10.0 | 15 (20) | ok |
| Sample_1933 | 53 | heart | 10x 5' v1 | 1744 | 1741 | 3 | 14868 | 300 / 500 / 10.0 | 15 (15) | ok |
| Sample_1934 | 62 | heart | 10x 5' v1 | 3849 | 3847 | 2 | 15685 | 300 / 500 / 10.0 | 15 (15) | ok |
| Sample_1935 | 61 | heart | 10x 5' v1 | 2798 | 2797 | 1 | 15156 | 300 / 500 / 10.0 | 15 (15) | ok |
| Sample_1936 | 60 | heart | 10x 5' v1 | 3965 | 3960 | 5 | 15449 | 300 / 500 / 10.0 | 15 (15) | ok |
| Sample_1939 | 27 | heart | 10x 5' v1 | 11813 | 11781 | 29 | 16747 | 300 / 500 / 10.0 | 15 (20) | ok |
| Sample_1940 | 44 | heart | 10x 5' v1 | 3967 | 3965 | 2 | 15651 | 300 / 500 / 10.0 | 15 (15) | ok |
| Sample_1941 | 9 | heart | 10x 5' v1 | 5337 | 5334 | 3 | 16339 | 300 / 500 / 10.0 | 15 (20) | ok |
| Sample_1943 | 75 | heart | 10x 5' v1 | 5535 | 5530 | 5 | 16449 | 300 / 500 / 10.0 | 21 (20) | ok |
| Sample_1945 | 39 | heart | 10x 5' v1 | 5899 | 5895 | 3 | 15955 | 300 / 500 / 10.0 | 15 (20) | ok |
| Sample_1946 | 71 | heart | 10x 5' v1 | 8869 | 8859 | 10 | 16595 | 300 / 500 / 10.0 | 15 (20) | ok |
| Sample_1950 | 40 | heart | 10x 5' v1 | 2899 | 2895 | 4 | 15417 | 300 / 500 / 10.0 | 18 (15) | ok |
| Sample_3443 | 35 | brain | 10x 3' v2 | 24241 | 5877 | 2 | 22283 | 300 / 0 / 10.0 | 15 (20) | ok |
| Sample_3447 | 34 | brain | 10x 3' v2 | 80129 | 5344 | 1 | 23416 | 500 / 0 / 10.0 | 15 (20) | ok |
| Sample_3450 | 68 | brain | 10x 3' v2 | 74513 | 3838 | 78 | 23939 | 300 / 0 / 10.0 | 15 (15) | ok |
| Sample_3455 | 64 | brain | 10x 3' v2 | 35988 | 5446 | 132 | 22822 | 300 / 0 / 10.0 | 15 (20) | ok |
| Sample_3458 | 34 | brain | 10x 3' v2 | 24185 | 3745 | 27 | 23848 | 300 / 0 / 10.0 | 15 (15) | ok |
| Sample_3460 | 61 | brain | 10x 3' v2 | 47755 | 3963 | 1 | 20740 | 300 / 0 / 10.0 | 15 (15) | ok |

All 20 input files present (heart 13, brain 7); all kept. Genes: kept if detected in >=3 cells. HVG = 3000 (seurat flavour), PCA on HVGs only, X is log-normalized over all genes, raw counts in `layers['counts']`.

**Skipped / adapted**
- Heart samples were already filtered upstream (every cell has >=~900 counts, mito <5%, no empty droplets), so only a light safety filter was applied (>=300 genes, >=500 counts, mito <10%); it removed almost nothing. Heart mito is low (nuclei-like), so no raised mito cut-off was needed.
- All X were raw integer counts, none normalized or scaled. No existing obs annotation was changed.
- Brain files were raw droplets (median ~100 counts, big ambient/empty peak): cut at >=300 genes (valley in the log-genes histogram), mito <10%. Sample 3447 has a higher ambient peak (~170 genes), so used >=500 genes.

**Doublets:** Scrublet (random_state=0) on raw counts after the cell filter. Rates were 0.02-2.4%, none above 20%, so no histograms were needed. These are low for this kind of data, so Scrublet may be under-calling.

**Re-run:** the first run of 1931 and 3444 crashed on a numpy cross-product bug in my PC-picking code; fixed and re-ran those two (outputs overwritten). Nothing else re-run.

**PCs / neighbours:** number of PCs from an elbow rule on the variance-ratio curve (clipped to 15-40); most samples landed at 15 (1943: 21, 1950: 18). Neighbours 15 / 20 for <5000 / <20000 cells. UMAP random_state=0.
