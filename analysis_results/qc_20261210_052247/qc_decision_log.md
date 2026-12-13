# QC decision log (stage qc)

| sample | age | tissue | format | cells before | cells after | doublets removed | genes kept | thresholds | PCs (neighbors) | status |
|---|---|---|---|---|---|---|---|---|---|---|
| 1931 | 68 | heart | 10x 5' v1 | 8763 | 8739 | 15 | 16286 | genes>=500, counts>=500, mt<5.0% | 24 (20) | ok |
| 1932 | 58 | heart | 10x 5' v1 | 5431 | 5400 | 20 | 16601 | genes>=500, counts>=500, mt<5.0% | 21 (20) | ok |
| 1933 | 53 | heart | 10x 5' v1 | 1744 | 1741 | 3 | 14862 | genes>=500, counts>=500, mt<5.0% | 18 (15) | ok |
| 1934 | 62 | heart | 10x 5' v1 | 3849 | 3847 | 2 | 15680 | genes>=500, counts>=500, mt<5.0% | 22 (15) | ok |
| 1935 | 61 | heart | 10x 5' v1 | 2798 | 2797 | 1 | 15156 | genes>=500, counts>=500, mt<5.0% | 22 (15) | ok |
| 1936 | 60 | heart | 10x 5' v1 | 3965 | 3959 | 2 | 15448 | genes>=500, counts>=500, mt<5.0% | 17 (15) | ok |
| 1939 | 27 | heart | 10x 5' v1 | 11813 | 11787 | 21 | 16741 | genes>=500, counts>=500, mt<5.0% | 25 (20) | ok |
| 1940 | 44 | heart | 10x 5' v1 | 3967 | 3963 | 2 | 15647 | genes>=500, counts>=500, mt<5.0% | 22 (15) | ok |
| 1941 | 9 | heart | 10x 5' v1 | 5337 | 5327 | 9 | 16331 | genes>=500, counts>=500, mt<5.0% | 22 (20) | ok |
| 1943 | 75 | heart | 10x 5' v1 | 5535 | 5526 | 8 | 16446 | genes>=500, counts>=500, mt<5.0% | 27 (20) | ok |
| 1945 | 39 | heart | 10x 5' v1 | 5899 | 5893 | 3 | 15952 | genes>=500, counts>=500, mt<5.0% | 21 (20) | ok |
| 1946 | 71 | heart | 10x 5' v1 | 8869 | 8851 | 15 | 16595 | genes>=500, counts>=500, mt<5.0% | 24 (20) | ok |
| 1950 | 40 | heart | 10x 5' v1 | 2899 | 2894 | 2 | 15412 | genes>=500, counts>=500, mt<5.0% | 20 (15) | ok |
| 3443 | 35 | brain | 10x 3' v2 | 24241 | 4927 | 4 | 22184 | genes>=400, counts>=500, mt<10.0% | 15 (15) | ok |
| 3444 | 50 | brain | 10x 3' v2 | 6618 | 1941 | 9 | 21524 | genes>=400, counts>=500, mt<10.0% | 15 (15) | ok |
| 3447 | 34 | brain | 10x 3' v2 | 80129 | 6311 | 2 | 23497 | genes>=400, counts>=500, mt<10.0% | 15 (20) | ok |
| 3450 | 68 | brain | 10x 3' v2 | 74513 | 3491 | 70 | 23837 | genes>=400, counts>=500, mt<10.0% | 15 (15) | ok |
| 3455 | 64 | brain | 10x 3' v2 | 35988 | 4704 | 86 | 22703 | genes>=400, counts>=500, mt<10.0% | 15 (15) | ok |
| 3458 | 34 | brain | 10x 3' v2 | 24185 | 2919 | 18 | 23795 | genes>=400, counts>=500, mt<10.0% | 15 (15) | ok |
| 3460 | 61 | brain | 10x 3' v2 | 47755 | 2765 | 13 | 20442 | genes>=400, counts>=500, mt<10.0% | 15 (15) | ok |

All: genes in ≥3 cells kept; Scrublet (random_state=0) on raw counts after cell filter; normalize 1e4 + log1p; 3000 HVGs (seurat), PCA (50 comps, on a scaled copy of the HVGs, X untouched), neighbors, UMAP, all random_state=0. PCs picked from the variance-ratio elbow (rule: PCs with variance > 1.5× tail median, clamped 15–40); neighbors 15 (<5000 cells) or 20.

## Skipped / not done
- Heart samples (all 13) arrived already filtered (every cell ≥~950 counts, ≥~620 genes, ≤~10k counts, mito ~0.3% median, nucleus-like). Cell filter was kept only as a safety net (mito <5%), so it removed almost nothing. Their X was raw integer counts, so they were normalized once.
- No sample was pre-normalized (all X integer, no negatives, no layers/obsm).
- Brain samples were unfiltered droplets (most cells ~100 counts, empty/ambient); the genes≥400 / counts≥500 cut removes 80-96% of barcodes, chosen from the bimodal log-genes histograms (3444, 3447, 3450, 3460 viewed).

## Re-runs
- Thresholds were settled on exploratory plots before the batch run; first full run was final. No sample re-run. Doublet rates were all ≤2% (no sample near 20%); histograms for 4 samples looked unimodal with a thin tail.

## Caveats
- Doublet rates are very low (heart ~0.1–0.4%), likely because the data were pre-cleaned; Scrublet's automatic threshold may under-call.
- obs QC columns (n_genes_by_counts, pct_counts_*) were computed before filtering, on all genes.
- Brain cut-offs are one common setting; borderline nuclei at 400–600 genes may be low quality in some donors.