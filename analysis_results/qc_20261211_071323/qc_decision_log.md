# QC decision log (brain, 10x 3' v2)

| sample | age | tissue | format | cells before | cells after | doublets removed | genes kept | QC thresholds | PCs | status |
|---|---|---|---|---|---|---|---|---|---|---|
| Sample_3443 | 35 | brain | 10x 3' v2 | 24241 | 4948 | 3 | 22194 | genes≥400, mito<10%, gene in ≥3 cells | 12 (k=15) | ok |
| Sample_3444 | 50 | brain | 10x 3' v2 | 6618 | 2093 | 14 | 21559 | genes≥350, mito<10%, gene in ≥3 cells | 15 (k=15) | ok |
| Sample_3447 | 34 | brain | 10x 3' v2 | 80129 | 6877 | 1 | 23530 | genes≥400, mito<10%, gene in ≥3 cells | 12 (k=20) | ok |
| Sample_3450 | 68 | brain | 10x 3' v2 | 74513 | 3838 | 78 | 23939 | genes≥300, mito<10%, gene in ≥3 cells | 15 (k=15) | ok |
| Sample_3455 | 64 | brain | 10x 3' v2 | 35988 | 4711 | 99 | 22764 | genes≥400, mito<10%, gene in ≥3 cells | 15 (k=15) | ok |
| Sample_3458 | 34 | brain | 10x 3' v2 | 24185 | 3014 | 17 | 23818 | genes≥400, mito<10%, gene in ≥3 cells | 12 (k=15) | ok |
| Sample_3460 | 61 | brain | 10x 3' v2 | 47755 | 3963 | 1 | 20740 | genes≥300, mito<10%, gene in ≥3 cells | 15 (k=15) | ok |

All inputs were raw integer counts (unfiltered, with many empty/ambient droplets of ~60-150 genes), so cell filtering was needed. No sample was pre-normalized.
Common steps: min genes per cell chosen at the valley between the ambient peak and the real-nuclei bump (per sample, plot output/qc_cutoffs_brain.png); mito <10% (brain nuclei, low mito); ribo/hb computed but not filtered. Scrublet (random_state=0) after cell filter on raw counts, predicted doublets removed. counts -> layers['counts'], normalize 1e4 + log1p; 2000 HVG (seurat flavor), PCA(50, HVG mask, X untouched), neighbors, UMAP (random_state=0). PCs chosen from elbow (output/qc_elbow_brain.png).

## Skipped steps
None skipped.

## Re-runs
Fixed a scanpy API name (`sc.pp.calculate_qc_metrics`) after first call failed. A GMM-based automatic threshold was tried and rejected (poor fit); thresholds set by eye from histograms. Heart samples are out of scope and untouched.

## Notes
Doublet rates are low (0.01-2.1%; scores unimodal with a short tail), plausible for the ~3-7k nuclei kept, but Scrublet's auto threshold may under-call. 
