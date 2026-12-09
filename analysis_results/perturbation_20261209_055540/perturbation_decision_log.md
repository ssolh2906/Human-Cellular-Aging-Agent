# Perturbation decision log (CellOracle, heart)

**Inputs (this pipeline run 20261209_021453).** Pseudotime `analysis_results/pseudotime_20261209_054555`; GRN `analysis_results/grn_20261209_022950` (hub_tfs.csv, regulons_<tag>.csv). Output: `analysis_results/perturbation_20261209_055540`. Inputs were not edited.
**Checks.** Sample_1941 is absent from all pseudotime h5ads. Age groups are `young`/`old` as recorded in the pseudotime output (split <55 / >=55); not reassigned; root donor Sample_1939 unchanged.
**Software.** CellOracle 0.18.0 in `.venv-celloracle` (run via the fixed `src/06_perturbation/run_celloracle.py`). Base GRN: CellOracle human promoter base GRN (`hg19_gimmemotifsv5_fpr2`), no matched ATAC available.
**Settings.** `--gene-set hubs_targets` (HVGs + hub TFs + regulon targets, rebuilt from processed h5ad), `--n-null 100`, null seed 0, n_jobs 8, 50 PCs, KNN k=30, GRN alpha 10, 20 bagging, 3 propagation steps. Raw counts layer, gene symbols. Each cell type run once, in sequence; logs in `celloracle_<tag>.log`.
**Pre-specified mode:** KO if direction_activity = up_with_age, OE if down_with_age. Each TF counted once; KO and OE are near mirror images (effect correlation -0.95 to -1.0).

## Per cell type
| cell type | donors young/old (healthy y/o) | genes | hubs | simulated | skipped |
|---|---|---|---|---|---|
| cardiomyocytes | 4/7 (2/3) | 2586 | 3 | 3 (FOSL2, HLTF, NFIA) | none |
| endocardial cells | - | - | 0 | - | **No run**: hub_tfs.csv has no endocardial hub TFs; runner stopped with "No hub TF candidates" (exit 1). No h5ad problem. |
| endothelial cells | 5/7 (3/3) | 1965 | 1 | 1 (ATF3) | none |
| fibroblasts | 5/7 (3/3) | 2367 | 10 | 9 | CHD1 (not in base GRN) |
| macrophages | - | - | 2 listed | 0 | **Skipped by pseudotime stage** (8 donors >=20 cells; only 1 healthy young donor); no h5ad |
| pericytes | 5/7 (3/3) | 2117 | 5 | 4 | CHD1 (not in base GRN) |

## Results (exploratory; pre-specified mode, reversal cosine, percentile vs 100 random TFs)
Smallest possible p is about 0.01. Summary: `perturbation_summary.csv`; figures `fig8_null_<tag>.png`.
- Endothelial ATF3 KO: all-donor cos 0.40, 100th pct (p 0.01, BH across all hubs 0.08); healthy-only cos -0.05, 6th pct. Not consistent across scoring.
- Fibroblast WT1 KO: all 0.29 (100th, p 0.01); healthy 0.33 (91st, p 0.10).
- Fibroblast FOSL2 KO: all 0.15 (94th, p 0.07); healthy 0.51 (100th, p 0.01). ARNT KO: all 0.14 (90th); healthy 0.48 (98th, p 0.03).
- Cardiomyocyte NFIA OE: all 0.21 (95th, p 0.06); healthy 0.33 (97th, p 0.04). FOSL2 KO and HLTF OE: low/negative.
- Pericytes: all four hubs within the random range (p 0.22-0.51 all donors).
- Negative or near-zero in fibroblast EGR1, KLF3 (all donors), FOS and others; these are not negative biology, only no support in this model.
- No result has BH < 0.05 across all hubs (min 0.084).

## Limitations
Few donors (11-12), weak age signals (no regulon passed FDR in GRN stage; no pseudotime age test passed). Pseudotime is an expression-derived coordinate, not an aging score; cardiomyocyte and fibroblast axes mainly reflect donor ordering. Hubs were selected for age-associated activity and their regulon targets were added to the gene space, so beating random TFs partly reflects selection; null TFs not matched on expression/out-degree (recorded in null score files). Healthy-only score uses healthy old donors' shifts but the network includes all donors. Promoter base GRN, not cell-type-specific. Predictions are computational hypotheses, not experimental perturbations, and do not show rejuvenation. Many hubs tested (17), nominal p-values unadjusted unless stated.
