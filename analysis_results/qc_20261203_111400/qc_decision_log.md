# QC decision log (qc_20261203_111400)

| sample | age | tissue | format | cells before | cells after | genes kept | thresholds (min genes / min counts / max %mt) | PCs / neighbors | status |
|---|---|---|---|---|---|---|---|---|---|
| 1931 | 68 | heart | 10x 5' v1 | 8763 | 8762 | 16288 | 200 / 500 / 5% | 15 / 20 | OK |
| 1932 | 58 | heart | 10x 5' v1 | 5431 | 5421 | 16612 | 200 / 500 / 5% | 20 / 20 | OK |
| 1933 | 53 | heart | 10x 5' v1 | 1744 | 1744 | 14868 | 200 / 500 / 5% | 15 / 15 | OK |
| 1934 | 62 | heart | 10x 5' v1 | 3849 | 3849 | 15685 | 200 / 500 / 5% | 15 / 20 | OK |
| 1935 | 61 | heart | 10x 5' v1 | 2798 | 2798 | 15156 | 200 / 500 / 5% | 15 / 15 | OK |
| 1936 | 60 | heart | 10x 5' v1 | 3965 | 3963 | 15449 | 200 / 500 / 5% | 15 / 20 | OK |
| 1939 | 27 | heart | 10x 5' v1 | 11813 | 11811 | 16751 | 200 / 500 / 5% | 17 / 30 | OK |
| 1940 | 44 | heart | 10x 5' v1 | 3967 | 3965 | 15649 | 200 / 500 / 5% | 16 / 20 | OK |
| 1941 | 9 | heart | 10x 5' v1 | 5337 | 5336 | 16337 | 200 / 500 / 5% | 15 / 20 | OK |
| 1943 | 75 | heart | 10x 5' v1 | 5535 | 5535 | 16449 | 200 / 500 / 5% | 22 / 20 | OK |
| 1945 | 39 | heart | 10x 5' v1 | 5899 | 5898 | 15955 | 200 / 500 / 5% | 17 / 20 | OK |
| 1946 | 71 | heart | 10x 5' v1 | 8869 | 8866 | 16595 | 200 / 500 / 5% | 16 / 20 | OK |
| 1950 | 40 | heart | 10x 5' v1 | 2899 | 2896 | 15415 | 200 / 500 / 5% | 20 / 15 | OK |
| 3443 | 35 | brain | 10x 3' v2 | 24241 | 4931 | 22188 | 400 / 500 / 10% | 15 / 20 | OK |
| 3444 | 50 | brain | 10x 3' v2 | 6618 | 1950 | 21541 | 400 / 500 / 10% | 15 / 15 | OK |
| 3447 | 34 | brain | 10x 3' v2 | 80129 | 6313 | 23498 | 400 / 500 / 10% | 15 / 20 | OK |
| 3450 | 68 | brain | 10x 3' v2 | 74513 | 3561 | 23915 | 400 / 500 / 10% | 15 / 20 | OK |
| 3455 | 64 | brain | 10x 3' v2 | 35988 | 4790 | 22763 | 400 / 500 / 10% | 15 / 20 | OK |
| 3458 | 34 | brain | 10x 3' v2 | 24185 | 2937 | 23810 | 400 / 500 / 10% | 15 / 15 | OK |
| 3460 | 61 | brain | 10x 3' v2 | 47755 | 2778 | 20461 | 400 / 500 / 10% | 15 / 15 | OK |

Genes: kept if detected in >=3 cells after cell filtering. HVG: 2000 (seurat), PCA on scaled HVG copy (random_state=0); `X` is log1p(CP10k) over all genes, `layers['counts']` = raw int counts. `X_pca` holds only the chosen PCs. UMAP random_state=0. Per-cell QC plots: `output/qc_plots/`.

## Skipped / notes
- No sample was already normalized: all 20 had integer raw counts, no layers/obsm. Nothing was skipped.
- Heart files were already filtered upstream (every cell has ~900-9,500 UMIs, >=~370 genes). Only mild filters were applied (almost nothing removed). Heart mito is very low (99th pct ~2-4%), so the 5% cut-off is conservative, not a cardiomyocyte allowance.
- Brain files still held mostly empty/ambient droplets (a large peak at ~100 genes). The 400-gene cut sits in the valley between that peak and the real nuclei (viewed for 3444, 3447). Mito 10% cut-off.
- No upper cut-off for doublets; no doublet detection. Hemoglobin and ribosomal % were computed but not used for filtering.
- PCs chosen by an elbow rule (max distance from chord on log variance, clamped to 15-40); neighbors 15/20/30 by cell number (<3000 / <10000 / more).

## Re-runs
- The first attempt on 1931 timed out at 120 s (numba compile on neighbors); it was re-run with a longer timeout. 3444 and 1931 were the test samples; same settings were used for all.
