# Perturbation (CellOracle) decision log

**Inputs (not edited).** Pseudotime: `analysis_results/pseudotime_age_anchored_1941_excluded_20261207` (six `pseudotime_<tag>.h5ad`; Sample_1941 absent, 12 donors per type; runner check passed). GRN: `analysis_results/grn_20261206_163454` (`hub_tfs.csv`, `regulons_<tag>.csv`). Both decision logs read first. The older `grn_20261130_150707` holds only a log, so it was not used. Cells for the gene space were rebuilt from `output/processed_h5ad`.

**Groups.** Existing `age_group` kept: young 5 donors (1933, 1939, 1940, 1945, 1950), old 7 (1931, 1932, 1934, 1935, 1936, 1943, 1946); healthy-only 3 young vs 3 old. No regrouping; root unchanged (Sample_1939, age 27).

**Software / model.** CellOracle 0.18.0 in `.venv-celloracle`, run by `src/06_perturbation/run_celloracle.py`, one cell type at a time. Base GRN: CellOracle's prebuilt human promoter GRN (`hg19_gimmemotifsv5_fpr2`); no matched ATAC-seq. Settings: raw counts, symbols, `--gene-set hubs_targets` (HVGs + hub TFs + regulon targets; rebuilt HVG counts matched input, r=1.0000, all types), PCA + KNN imputation, separate young/old links (alpha 10, bagging 20), 3 propagation steps, KO and moderate OE (capped at 2x max old imputed expression), donor-equal-weighted scores, `--n-null 100` random non-hub TFs (seed default). Summary with `summarize_perturbation.py` (BH across all hubs).

**Per-cell-type results.**
| cell type | cells x genes | hub candidates | simulated | skipped |
|---|---|---|---|---|
| cardiomyocytes | 5821 x 2128 | 2 | 1 (FOSL2) | ZNF407 (not in human promoter base GRN) |
| endocardial cells | 2166 x 2165 | 3 | 3 | none |
| endothelial cells | 6110 x 2336 | 4 | 4 | none |
| fibroblasts | 7478 x 3081 | 11 | 11 | none |
| macrophages | 5578 x 2072 | 1 | 1 | none |
| pericytes | 2353 x 2159 | 6 | 6 | none |
Total 27 candidates, 26 simulated. All six runs exited 0 (no failures); logs `celloracle_<tag>.log`. The one skip is a lack of base-GRN support, not a biological result. Null pools were 100-158 TFs; 100 were used per type.

**Results (pre-specified mode only, each TF counted once).** Empirical p ranges 0.010-0.91 (floor ~0.01). No hub passes BH across all hubs (min 0.129 all-donor; min 0.064 healthy-only). Nominal p<0.05 with all donors: fibroblast BACH2 (KO, cos 0.26), endocardial EGR1 (KO, 0.38), pericyte JUNB (KO, 0.30), fibroblast XBP1 (OE, 0.25), FOXN3 (KO), FOSL2 (KO), endothelial FOXO1 and FOSL2 (KO). EGR1 and JUNB and XBP1 do not hold in healthy donors (healthy cos -0.07, 0.15, -0.01). Healthy-only scores are higher for several fibroblast TFs and endothelial FOSL2 (p 0.01-0.03), but healthy-only uses only 3 vs 3 donors and the network is still fit on all donors. Cardiomyocyte FOSL2 and macrophage ELF2 are near the null median. FOSL2 appears in 4 cell types with different outcomes.

**KO vs OE.** `ko_oe_effect_correlation` is -0.95 to -1.00 everywhere: KO and OE are mirror images of one linear model, so they are one piece of evidence.

**Limitations.** Few donors (5 vs 7; 3 vs 3 healthy), weak age signals (only one regulon passed FDR for age activity in the GRN stage), age confounded with disease. Hubs were chosen for age-associated regulon activity and their targets were added to the gene space, so beating random TFs is partly selection. Null TFs are not matched on expression or out-degree. Base GRN is a generic promoter network (hg19), not tissue-specific. Many hub TFs were not in the input HVGs and were added from all-gene data. FOSL2/NFIL3-type regulons contain immediate-early genes that can reflect tissue handling. Palantir pseudotime was not used as an aging score. These are exploratory computational hypotheses from CellOracle simulations, not experimental perturbations and not evidence of rejuvenation. Multiple testing is weak (BH not passed). No scGPT/GEARS/validation run.
