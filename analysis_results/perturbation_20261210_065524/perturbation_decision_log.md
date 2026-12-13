# Perturbation (CellOracle) decision log, heart only, pipeline run 20261210_052228

**Inputs:** pseudotime `analysis_results/pseudotime_20261210_064852` (decision log read; excluded `Sample_1941` passed via `--exclude-samples`); GRN `analysis_results/grn_20261210_053940` (`hub_tfs.csv`, `regulons_<tag>.csv`; decision log read). Inputs not modified. Output: `analysis_results/perturbation_20261210_065524`.
**Age groups:** young/old exactly as stored in the pseudotime h5ad (young <50, old >=50). 4 young and 8 old donors (3 healthy young, 3 healthy old). Not reassigned; pseudotime root (Sample_1939) untouched. Palantir coordinate not used as an aging score.
**CellOracle:** version 0.18.0 (`.venv-celloracle`, Python 3.10). Base GRN: built-in human promoter base GRN `hg19_gimmemotifsv5_fpr2` (hg19, not cell-type specific, no ATAC).
**Settings (fixed runner, not changed):** `--gene-set hubs_targets` (HVGs + hub TFs + regulon targets, rebuilt from processed h5ad; HVG count check r=1.0000 for every type), 50 PCs, KNN k=30, bagging ridge alpha=10, 20 bags, 3 propagation steps, `--n-null 100`, null seed 0, 8 jobs. Scores: donor-equal-weighted, all donors and healthy donors.
**Primary test:** pre-specified mode (KO if up_with_age, OE if down_with_age). KO and OE are near mirror images (ko_oe_effect_correlation -0.95 to -1.0), so each TF counts once.

| cell type | genes in model | hub TFs | simulated | skipped | null TFs |
|---|---|---|---|---|---|
| cardiomyocytes | 2012 | 2 | 2 | none | 94 (only 94 eligible) |
| endocardial cells | 2047 | 1 | 1 | none | 100 |
| fibroblasts | 3190 | 19 | 17 | CHD1, ZNF704: absent from base GRN | 100 |
| macrophages | 2182 | 2 | 2 | none | 100 |
| pericytes | 2088 | 4 | 4 | none | 100 |

No cell type was skipped by the pseudotime stage among the 5 GRN cell types; every run exited with code 0. No failures. (Cell types not in the GRN/pseudotime stage were not run.) Logs: `celloracle_<tag>.log`.

## Results (exploratory; pre-specified mode, cosine = reversal direction score, percentile/p vs random non-hub TFs)
Smallest within-type BH: 0.021 (cardiomyocyte ATF3); across all types 0.129 (all donors) and 0.274 (healthy).
- Cardiomyocytes: ATF3 KO cos 0.42, pct 100, p 0.011 (healthy 0.53, pct 98.9, p 0.021); JUND KO 0.35, pct 97.9, p 0.032 (healthy 0.32, pct 92.6, p 0.084). Both positive in both scorings. But cardiomyocyte pseudotime mostly separates donors and neither hub holds in healthy donors (holds_healthy_only False).
- Fibroblasts: all-donor nominal p<0.05 for XBP1 OE (0.28), FOS KO, RUNX2 KO, EGR1 KO, ATF3 KO (cos 0.11-0.16), but none in healthy-only scoring (cos about 0, percentiles 5-47; sign flips for XBP1, FOS, EGR1, ATF3). FOSL2 KO is the opposite: negative all-donor (pct 7), healthy-only p 0.02. Within-type BH >= 0.135 for all. Not consistent.
- Macrophages: ETV6 OE all-donor p 0.04 (cos 0.27) but healthy cos -0.22 (pct 8); MAF KO p 0.09, healthy negative.
- Endocardial: ETS1 OE all-donor p 0.07, healthy cos -0.39 (pct 0).
- Pericytes: GLIS3, FOSL2, NFIA KO and ZBTB16 OE all p >= 0.12; small positive all/healthy for the three KOs. Nothing distinguishable from random.

## Limitations
- Small donor numbers (12 donors, 3 vs 3 healthy), weak age signal; pseudotime showed no age trend, and no hub TF's activity change holds in healthy donors only. Age is confounded with disease; the healthy-only score still uses a network fitted on all donors.
- Hubs were selected for age-associated regulons and their targets added to the gene space, so beating random TFs partly reflects selection. Null TFs are not matched for expression or out-degree. Empirical p only compares with random TFs in the same model (min ~0.01); ~26 hubs tested, so a few nominal p<0.05 are expected by chance. Cardiomyocyte null has 94 TFs.
- Base GRN is generic hg19 promoter motifs, not heart-specific. Linear model, KO and OE mirror each other; no feedback, protein or signaling effects. Predictions are not experimental perturbations and are not evidence that any TF rejuvenates cells. No scGPT/GEARS/validation run.
- Summary-script plotting emitted only matplotlib deprecation warnings.
