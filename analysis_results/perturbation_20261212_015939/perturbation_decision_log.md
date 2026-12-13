# Perturbation (CellOracle) decision log, run perturbation_20261212_015939

**Inputs (this pipeline run only).** Pseudotime `analysis_results/pseudotime_20261212_014947` (h5ad per cell type, `excluded_samples.txt` = Sample_1941, passed via `--exclude-samples`). GRN `analysis_results/grn_20261212_004623` (`hub_tfs.csv`, `regulons_<tag>.csv`). Processed files `output/processed_h5ad` (for the all-gene rebuild). Inputs were not edited.
**Age groups.** Used as recorded by pseudotime/GRN (heart young < 53 y, old >= 53 y); not reassigned. Pseudotime root unchanged. Tissues not pooled (heart only run).
**Software/settings.** CellOracle 0.18.0 (`.venv-celloracle`, Python 3.10). Base GRN: human promoter, `hg19_gimmemotifsv5_fpr2` (not cell-type specific, no ATAC). `--gene-set hubs_targets` (HVGs + hub TFs + regulon targets), 50 PCs, KNN k=30, bagging ridge alpha=10, 20 bags, 3 propagation steps, `--n-null 100`, null seed 0, 8 jobs. Pre-specified mode: KO if `up_with_age`, OE if `down_with_age`. Summary: `summarize_perturbation.py`; report figures `fig8_null_<tag>.png` via `rf.fig_perturbation_null`.

## Cell types
| cell type | donors young/old (healthy y/o) | hubs | simulated | skipped |
|---|---|---|---|---|
| heart endocardial cells | 4/8 (3/3) | 1 | 1 (MXI1) | none |
| heart fibroblasts | 4/8 (3/3) | 9 | 7 | CHD1, GATA6: absent from base GRN |
| heart pericytes | 4/8 (3/3) | 3 | 2 (IRF2, STAT3) | CHD1: absent from base GRN |
| heart smooth muscle cells | 4/3 (3/3) | 6 | 5 | ZXDC: absent from base GRN |
Not run: heart cardiomyocytes and heart macrophages (pseudotime h5ad exists, but no hub TFs in `hub_tfs.csv`: "no hub TFs"). Brain astrocytes, neurons, OPCs (hubs exist) and oligodendrocytes: no pseudotime h5ad; pseudotime skipped brain (only one healthy young donor, so no group with >=2 healthy donors). No failures. No candidate was skipped for missing expression or missing old-model links. One run (smooth muscle) was interrupted by my own tool timeout and re-run from scratch; its log is the complete re-run.

## Results (exploratory; each TF counted once, in its pre-specified mode)
Null percentile / empirical p of reversal cosine vs 100 random non-hub TFs (all donors | healthy only). BH across all 15 hubs in `perturbation_summary.csv`.
- SMC THRB KO: cos 0.59, 98th pct (p=0.03) | 0.59, 98th (p=0.03). MECP2 KO: 0.53, 97th (0.04) | 0.51, 96th (0.05). TCF7L2 KO: 0.56, 97th (0.04) | 0.56, 97th (0.04). NFIA KO 76th/80th; BPTF KO 38th/41st. SMC BH (all types) 0.20 / 0.10 - none significant after BH.
- Fibroblasts: all-donor cosines near zero or negative (ATF3 0.10, 92nd; BACH2 0.02; ARID5B 0.01; FOXP1 -0.05; BCLAF1 -0.16; FOSL2 -0.20; KLF9 -0.22; p >= 0.09). Healthy-only: FOSL2 0.53 (100th, p=0.01), KLF9 0.52 (99th, p=0.02), BACH2 0.38 (97th, p=0.04); FOXP1 0.30 (94th), ATF3 -0.00. All-donor and healthy-only scores disagree in sign for ATF3, FOXP1, BCLAF1, FOSL2, KLF9, so these are not robust.
- Pericytes: IRF2 OE -0.14 (24th) | -0.15 (20th); STAT3 KO -0.01 (21st) | 0.38 (99th, p=0.02), sign differs between scorings.
- Endocardial MXI1 OE: -0.47 (8th) | -0.66 (1st): predicted shift goes against young-minus-old.
- No hub has BH < 0.05 across all types (smallest 0.099).

## Limitations
- Very few donors (12 heart donors; 3 healthy old and 3 healthy young; SMC only 3 old donors) and weak age signals; the GRN age effects were not significant after BH. Healthy-only scoring uses shifts from healthy old donors, but the network is fitted on all donors.
- Pseudotime axes for these cell types mostly do not follow age (fibroblast order fragile); the pseudotime coordinate is not an aging score. Cells cluster by donor, so signatures are mostly donor-level.
- Hubs were chosen for age-linked regulon activity and their targets were added to the gene space, so beating random TFs partly reflects selection. Null TFs not matched on expression or out-degree (both recorded in null scores). Smallest possible p ~0.01. Many tests, no multiple-testing support.
- KO and OE are near mirror images (effect correlation about -0.98 to -1.0) and are one piece of evidence, not two. Linear model; no feedback, signaling or protein effects. Generic hg19 promoter base GRN, not tissue-specific; some hubs (CHD1, GATA6, ZXDC) cannot be modelled.
- These are computational hypotheses, not evidence that any TF rejuvenates cells, and not experimental perturbations.
