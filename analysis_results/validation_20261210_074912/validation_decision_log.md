# Validation decision log (Step 5, proposal only), pipeline run 20261210_052228

**Perturbation run used (read only, not modified):** `analysis_results/perturbation_20261210_065524`. Its decision log was read first.
**scGPT folder used:** `analysis_results/scgpt_20261210_072842` (decision log read). scGPT agrees (both scGPT p<0.10, `scgpt_near`) with **0 of 2** shortlisted candidates. ATF3: scGPT p 0.317 all / 0.034 healthy. JUND: p 0.119 / 0.092. scGPT does not change the shortlist; it shares hubs, donors and selection with CellOracle, so any agreement is consistency, not replication.
**Output folder:** `analysis_results/validation_20261210_074912`. No simulation, scoring or wet-lab work was done here. Processed h5ad files not used.

## Thresholds (script defaults, unchanged)
Alpha 0.05, near-miss 0.10 on the empirical p in both scorings; BH <0.05 in both scorings for `passes_bh`. Pre-specified mode only, one row per cell type x TF.

## Shortlist
28 hub pairs; 26 simulated (CHD1 and ZNF704 absent from base GRN); **2 shortlisted**: cardiomyocyte ATF3 KO (beats null in both scorings, p 0.011/0.021) and cardiomyocyte JUND KO (near miss, p 0.032/0.084). **0 pass BH** (smallest all-donor q 0.129, healthy 0.274). Both are knockouts (loss of function). No other cell type has a candidate; fibroblast signals (XBP1, FOS, EGR1, ATF3, RUNX2) are all-donor only and not seen in healthy-only scoring.

## Figure
Dot grid `fig9_candidates.png` (28 hub pairs, at most 32), drawn with `rf.fig_candidate_grid` and viewed.

## Stress-gene flag
Shortlisted: **ATF3 and JUND** (both flagged, discussed in the plan). Flagged but not shortlisted: pericyte FOSL2, fibroblast NFIL3, ATF3, FOS, FOSL2, EGR1. Age signal in these may be a tissue-handling artifact.

## DGIdb
Endpoint `https://dgidb.org/api/graphql`, queried 2026-12-10, cache `analysis_results/validation_cache/dgidb_cache.json`. The query succeeded.
| gene | interactions | approved drugs |
|---|---|---|
| ATF3 | 2 | 2 (progesterone, trofinetide) |
| JUND | 1 | 1 (clozapine) |
None has a stated directionality or interaction type, so none is a documented inhibitor; no drug is proposed. Genetic tools (CRISPRi/RNAi) are suggested instead (my reasoning, not a drug record). Categories: both "transcription factor"; JUND also tumour suppressor / TF complex (GO).

## Limitations carried over
- 12 donors (4 young, 8 old; 3 vs 3 healthy), weak age signal, no age trend in pseudotime; age confounded with disease. Neither shortlisted hub holds in healthy donors alone (`holds_healthy_only` False); cardiomyocyte pseudotime mostly separates donors.
- Hubs were selected for age-associated regulons; null TFs not matched on expression or out-degree; empirical p minimum about 0.01 (cardiomyocyte null has 94 TFs); about 26 hubs tested, so nominal p<0.05 is expected by chance.
- Generic hg19 promoter base GRN, linear model, KO and OE mirror each other, no feedback or protein effects. All-donor and healthy-only scores come from one network fitted on all donors.
- scGPT is zero-shot, embedding-space only, and uncorrelated with CellOracle across hubs (Spearman 0.02).
- Clock and cell-model suggestions are my own reasoning; I could not confirm clock validation in cardiomyocytes.
All candidates are hypotheses for a laboratory to test; none is validated.
