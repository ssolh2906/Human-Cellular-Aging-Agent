# Age-anchored pseudotime decision log

- **Inputs:** GRN `analysis_results/grn_20261206_163454`; DE markers `analysis_results/de_markers_20261206_162541` (same DE folder named in the GRN log). Heart only; cell-type tags map to their corresponding `obs['cell_type']` labels: `cardiomyocytes` → `cardiomyocytes`, `endocardial_cells` → `endocardial cells`, `endothelial_cells` → `endothelial cells`, `fibroblasts` → `fibroblasts`, `macrophages` → `macrophages`, `pericytes` → `pericytes`.
- **Donors:** excluded Sample_1941 (age 9, dilated cardiomyopathy) from pooled matrices and all pseudotime tests. The included young/old split remains the GRN `age_group` split; healthy-only donors are ages 39, 40, 44 vs 68, 71, 75. All six listed cell types were run; unknown and flagged cells were excluded.
- **Included age groups:** young: 27 (Sample_1939), 39 (Sample_1945), 40 (Sample_1950), 44 (Sample_1940), 53 (Sample_1933); old: 58 (Sample_1932), 60 (Sample_1936), 61 (Sample_1935), 62 (Sample_1934), 68 (Sample_1931), 71 (Sample_1946), 75 (Sample_1943).
- **Root choice:** youngest remaining donor is Sample_1939 (age 27, diabetes). For each cell type, the root is the cell nearest that donor's centroid in multiscale diffusion space; alternative roots are sampled from the same donor. This uses age by design for a perturbation coordinate, not as independent evidence of aging. No post-hoc age-based flip was applied; `pseudotime_age` is the raw root-defined Palantir axis.
- **Per-cell-type inputs and roots:**
- cardiomyocytes: `1939_TWCM-11-78_CCGGTAGTCCTAGTGA` (Sample_1939), 5821 cells × 2000 HVGs, cap 548, 11 PCs, 7 multiscale components.
- endocardial_cells: `1939_TWCM-11-78_TCGCGAGTCGGACAAG` (Sample_1939), 2166 cells × 2000 HVGs, cap 200, 10 PCs, 8 multiscale components.
- endothelial_cells: `1939_TWCM-11-78_GCATGCGAGGGCTTCC` (Sample_1939), 6110 cells × 2000 HVGs, cap 585, 10 PCs, 5 multiscale components.
- fibroblasts: `1939_TWCM-11-78_TGCACCTAGATGTCGG` (Sample_1939), 7478 cells × 2000 HVGs, cap 653, 13 PCs, 7 multiscale components.
- macrophages: `1939_TWCM-11-78_CTTAACTAGGAGTCTG` (Sample_1939), 5578 cells × 2000 HVGs, cap 484, 12 PCs, 4 multiscale components.
- pericytes: `1939_TWCM-11-78_CGTCCATCAAGCCCAC` (Sample_1939), 2353 cells × 2000 HVGs, cap 209, 10 PCs, 2 multiscale components.
- **Donor mixing:** median same-donor nearest-neighbor share by type: cardiomyocytes 0.77, endocardial_cells 0.47, endothelial_cells 0.32, fibroblasts 0.68, macrophages 0.43, pericytes 0.33.
- **Re-runs:** separate age-anchored run excluding the 9-year-old donor; the previous blind-root outputs were not overwritten. No Yamanaka-factor samples are available in this dataset.
