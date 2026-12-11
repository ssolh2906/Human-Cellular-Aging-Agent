# QC decision log (heart, run qc_20261211_084749)

| sample | age | tissue | format | cells before | cells after | doublets | genes kept | QC thresholds | PCs (neighbors) | status |
|---|---|---|---|---|---|---|---|---|---|---|
| Sample_1931 | 68 | heart | 10x 5' v1 | 8763 | 8738 | 15 | 16288 | genes 500–3764, counts ≥800, mito <5% | 20 (30) | ok |
| Sample_1932 | 58 | heart | 10x 5' v1 | 5431 | 5400 | 20 | 16612 | genes 500–4037, counts ≥800, mito <5% | 19 (20) | ok |
| Sample_1933 | 53 | heart | 10x 5' v1 | 1744 | 1741 | 3 | 14868 | genes 500–3663, counts ≥800, mito <5% | 18 (15) | ok |
| Sample_1934 | 62 | heart | 10x 5' v1 | 3849 | 3847 | 2 | 15685 | genes 500–4161, counts ≥800, mito <5% | 21 (20) | ok |
| Sample_1935 | 61 | heart | 10x 5' v1 | 2798 | 2797 | 1 | 15156 | genes 500–3666, counts ≥800, mito <5% | 19 (15) | ok |
| Sample_1936 | 60 | heart | 10x 5' v1 | 3965 | 3959 | 2 | 15449 | genes 500–3665, counts ≥800, mito <5% | 16 (20) | ok |
| Sample_1939 | 27 | heart | 10x 5' v1 | 11813 | 11787 | 21 | 16747 | genes 500–4378, counts ≥800, mito <5% | 19 (30) | ok |
| Sample_1940 | 44 | heart | 10x 5' v1 | 3967 | 3963 | 2 | 15649 | genes 500–4580, counts ≥800, mito <5% | 19 (20) | ok |
| Sample_1941 | 9 | heart | 10x 5' v1 | 5337 | 5327 | 9 | 16337 | genes 500–4103, counts ≥800, mito <5% | 20 (20) | ok |
| Sample_1943 | 75 | heart | 10x 5' v1 | 5535 | 5526 | 8 | 16449 | genes 500–4552, counts ≥800, mito <5% | 23 (20) | ok |
| Sample_1945 | 39 | heart | 10x 5' v1 | 5899 | 5893 | 3 | 15955 | genes 500–4138, counts ≥800, mito <5% | 18 (20) | ok |
| Sample_1946 | 71 | heart | 10x 5' v1 | 8869 | 8851 | 15 | 16595 | genes 500–4172, counts ≥800, mito <5% | 19 (30) | ok |
| Sample_1950 | 40 | heart | 10x 5' v1 | 2899 | 2894 | 2 | 15415 | genes 500–4029, counts ≥800, mito <5% | 18 (15) | ok |

**Common settings:** genes in ≥3 cells; Scrublet (`random_state=0`) on raw counts after the cell filter; normalize to 1e4 + log1p; 2000 HVGs (seurat flavor), PCA on HVGs only (X stays full), UMAP `random_state=0`. PCs chosen from the variance-ratio plot (PCs above 1.5× the tail median, clipped to 15–40); neighbors 15/20/30 for <3000 / <8000 / larger samples.

**Findings / skipped steps**
- All 13 heart samples arrived as raw integer counts, but they look already filtered by the authors: all cells have ≥~600 genes and ~950–9500 counts, and mito is ≤5%. So my cut-offs removed almost nothing (0–11 cells per sample). No sample was normalized, so none was skipped for that reason.
- Mito fraction is very low (median ~0.3%), which suggests nuclei. So I did not raise the mito cut-off for cardiomyocytes. 5% matches the upper limit already in the data.
- Doublet rates are 0–0.4%, far below 20%. The data were probably doublet-filtered already. Scrublet still ran and its calls were removed. Score histograms (checked for 1931, 1933) show no clear second mode.
- Brain samples were out of scope and not touched.

**Re-runs:** none, apart from settling the approach on 1931 and 1933 first. The final code is the same for all 13 samples.
