# QC decision log (qc_20261206_161653)

| sample | age | tissue | format | cells before | cells after | genes kept | QC thresholds | PCs (neighbors) | status |
|---|---|---|---|---|---|---|---|---|---|
| 1931 | 68.0 | heart | 10x 5' v1 | 8763 | 8763 | 16288 | none (already filtered: counts 900-9500, mt<5.5%) | 20 (20) | pre-filtered, cells kept |
| 1932 | 58.0 | heart | 10x 5' v1 | 5431 | 5431 | 16617 | none (already filtered: counts 900-9500, mt<5.5%) | 19 (20) | pre-filtered, cells kept |
| 1933 | 53.0 | heart | 10x 5' v1 | 1744 | 1744 | 14868 | none (already filtered: counts 900-9500, mt<5.5%) | 18 (15) | pre-filtered, cells kept |
| 1934 | 62.0 | heart | 10x 5' v1 | 3849 | 3849 | 15685 | none (already filtered: counts 900-9500, mt<5.5%) | 20 (15) | pre-filtered, cells kept |
| 1935 | 61.0 | heart | 10x 5' v1 | 2798 | 2798 | 15156 | none (already filtered: counts 900-9500, mt<5.5%) | 20 (15) | pre-filtered, cells kept |
| 1936 | 60.0 | heart | 10x 5' v1 | 3965 | 3965 | 15449 | none (already filtered: counts 900-9500, mt<5.5%) | 17 (15) | pre-filtered, cells kept |
| 1939 | 27.0 | heart | 10x 5' v1 | 11813 | 11813 | 16751 | none (already filtered: counts 900-9500, mt<5.5%) | 23 (20) | pre-filtered, cells kept |
| 1940 | 44.0 | heart | 10x 5' v1 | 3967 | 3967 | 15651 | none (already filtered: counts 900-9500, mt<5.5%) | 20 (15) | pre-filtered, cells kept |
| 1941 | 9.0 | heart | 10x 5' v1 | 5337 | 5337 | 16339 | none (already filtered: counts 900-9500, mt<5.5%) | 19 (20) | pre-filtered, cells kept |
| 1943 | 75.0 | heart | 10x 5' v1 | 5535 | 5535 | 16449 | none (already filtered: counts 900-9500, mt<5.5%) | 23 (20) | pre-filtered, cells kept |
| 1945 | 39.0 | heart | 10x 5' v1 | 5899 | 5899 | 15955 | none (already filtered: counts 900-9500, mt<5.5%) | 19 (20) | pre-filtered, cells kept |
| 1946 | 71.0 | heart | 10x 5' v1 | 8869 | 8869 | 16595 | none (already filtered: counts 900-9500, mt<5.5%) | 22 (20) | pre-filtered, cells kept |
| 1950 | 40.0 | heart | 10x 5' v1 | 2899 | 2899 | 15417 | none (already filtered: counts 900-9500, mt<5.5%) | 19 (15) | pre-filtered, cells kept |
| 3443 | 35 | brain | 10x 3' v2 | 24241 | 4599 | 22134 | genes 450-8000, counts>=500, mt<10.0% | 12 (15) | QC filtered |
| 3444 | 50 | brain | 10x 3' v2 | 6618 | 1834 | 21472 | genes 450-8000, counts>=500, mt<10.0% | 10 (15) | QC filtered |
| 3447 | 34 | brain | 10x 3' v2 | 80129 | 5997 | 23428 | genes 450-8000, counts>=500, mt<10.0% | 11 (20) | QC filtered |
| 3450 | 68 | brain | 10x 3' v2 | 74513 | 3434 | 23873 | genes 450-8000, counts>=500, mt<10.0% | 10 (15) | QC filtered |
| 3455 | 64 | brain | 10x 3' v2 | 35988 | 4501 | 22726 | genes 450-8000, counts>=500, mt<10.0% | 11 (15) | QC filtered |
| 3458 | 34 | brain | 10x 3' v2 | 24185 | 2777 | 23637 | genes 450-8000, counts>=500, mt<10.0% | 12 (15) | QC filtered |
| 3460 | 61 | brain | 10x 3' v2 | 47755 | 2337 | 20320 | genes 450-8000, counts>=500, mt<10.0% | 10 (15) | QC filtered |

## Common settings
- All cells: genes in <3 cells removed; counts copied to `layers['counts']`; normalize to 1e4 + log1p; 2000 HVG (seurat flavour); PCA (50 comps, random_state=0) on a scaled copy of the HVGs, so `X` stays log-normalized over all genes; neighbors on `X_pca` using the chosen PCs; UMAP random_state=0.
- PCs chosen from the variance-ratio elbow (rule: PCs whose variance exceeds the PC30-50 tail mean + 1 SD, clamped to 10-40). Neighbors: 15 (<5k cells), 20 (<15k), 30 (larger).
- Brain thresholds picked from the bimodal gene-count distribution (empty droplets/ambient at ~100 genes; valley at ~450 genes in all 7 samples); mito < 10% (about the 97-98th percentile in the worst samples); max genes 8000 as a loose doublet guard.
- QC plots: `output/qc_plots/Sample_<id>_qc.png`.

## Skipped steps
- Heart (13 samples): data were already filtered (all cells have 900-9500 counts, >=200 genes, mito <5.5%, median mito 0.2-0.6%). Cell filtering skipped; only the gene filter was applied. Data were raw integer counts, so normalization was done once.

## Re-runs
- None needed after the first two test samples (1931, 3444); the same function was used for all. Heart samples with no cell filter, so 'before' = 'after'.
- Unmatched Ensembl IDs (~6% in heart, ~0% in brain) have the Ensembl ID as `var['symbol']`.