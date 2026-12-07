# Leave-one-out sensitivity: 9-year-old donor

Excluded Sample_1941 (age 9, dilated cardiomyopathy). The original analyses remain unchanged. The age-group labels are the saved labels: Sample_1941 is young; Sample_1933 (age 53) remains young. The cohort changes from 6 young / 7 old donors to 5 young / 7 old; the healthy/normal cohort remains 3 young / 3 old.

## Methods and scope

- DE was recalculated from each processed sample's `layers['counts']`, using the saved cell-type labels and the original pseudobulk log2-CPM Welch/Spearman workflow. Full-cohort effect sizes are checked against the saved DE tables.
- GRN age tests use the saved seed-0 AUCell matrices and the same >=10-target regulons. Sample_1941 is removed from donor-level tests; the GRN networks themselves were **not** refit without this donor.
- Pseudotime pooled matrices, HVGs, PCA, diffusion maps, roots and Palantir/DPT axes were refit without Sample_1941, using the original fixed cell-sampling cap and seed. Reported axis-age correlations use the raw axis direction because its sign is arbitrary.

## DE count summary

Welch-test FDR<0.05 gene counts (full → without Sample_1941):
- cardiomyocytes: 0 → 0 (none → none); full-vs-leave-out log2FC rank rho=0.92.
- endocardial_cells: 0 → 0 (none → none); full-vs-leave-out log2FC rank rho=0.96.
- endothelial_cells: 0 → 0 (none → none); full-vs-leave-out log2FC rank rho=0.95.
- fibroblasts: 1 → 1 (PTOV1-AS1 → PTOV1-AS1); full-vs-leave-out log2FC rank rho=0.91.
- macrophages: 0 → 0 (none → none); full-vs-leave-out log2FC rank rho=0.87.
- pericytes: 0 → 0 (none → none); full-vs-leave-out log2FC rank rho=0.93.

See `de_sensitivity_summary.csv` and the per-gene tests for details. Significance counts are descriptive, not a robust-signal claim.

## GRN activity summary

Pooled-variance t-test FDR<0.10 regulon counts (full → without Sample_1941):
- cardiomyocytes: 0 → 0 (none → none).
- endocardial_cells: 0 → 0 (none → none).
- endothelial_cells: 0 → 0 (none → none).
- fibroblasts: 1 → 1 (MEIS1(+) → MEIS1(+)).
- macrophages: 0 → 0 (none → none).
- pericytes: 0 → 0 (none → none).

See `grn_sensitivity_summary.csv` and the per-regulon tests. Because networks were not refit, this assesses donor leverage on age-association tests, not stability of inferred network structure.

## Pseudotime summary

See `pseudotime_age_tests.csv`, `pseudotime_donor_means.csv`, and the per-celltype `pseudotime_axis_stability_*.csv` files. 
- **cardiomyocytes:** raw-axis Spearman rho -0.07 (p=0.836, n=13) versus 0.18 (p=0.576, n=12) after refit; healthy-only rho 0.26 (p=0.658) vs 0.14 (p=0.803); shared-donor axis rank rho=0.75.
- **endocardial_cells:** raw-axis Spearman rho -0.09 (p=0.778, n=13) versus 0.01 (p=0.991, n=12) after refit; healthy-only rho 0.14 (p=0.803) vs 0.14 (p=0.803); shared-donor axis rank rho=0.99.
- **endothelial_cells:** raw-axis Spearman rho -0.20 (p=0.505, n=13) versus -0.02 (p=0.955, n=12) after refit; healthy-only rho 0.31 (p=0.564) vs 0.43 (p=0.419); shared-donor axis rank rho=0.87.
- **fibroblasts:** raw-axis Spearman rho 0.58 (p=0.04, n=13) versus 0.35 (p=0.266, n=12) after refit; healthy-only rho 0.66 (p=0.175) vs 0.71 (p=0.136); shared-donor axis rank rho=0.48.
- **macrophages:** raw-axis Spearman rho -0.18 (p=0.567, n=13) versus 0.28 (p=0.378, n=12) after refit; healthy-only rho -0.26 (p=0.658) vs 0.31 (p=0.564); shared-donor axis rank rho=0.89.
- **pericytes:** raw-axis Spearman rho -0.12 (p=0.709, n=13) versus 0.01 (p=0.991, n=12) after refit; healthy-only rho -0.03 (p=1) vs -0.03 (p=1); shared-donor axis rank rho=1.00.

A change in donor-rank ordering is not itself evidence of an age effect. Interpret rho and permutation p-values alongside the donor-level plots and the health-only results.
