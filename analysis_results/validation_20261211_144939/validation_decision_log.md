# Validation (Step 5) decision log - heart, run validation_20261211_144939
All outputs are an untested computational proposal; nothing is validated.

**Inputs.** Perturbation run read (read-only, never written): `analysis_results/perturbation_20261211_103114` (its `perturbation_decision_log.md` read first). scGPT folder used: `analysis_results/scgpt_20261211_142522` (its decision log read; passed with `--scgpt-dir`). Tissue: heart only. No processed h5ad, CellOracle, SCENIC, Palantir or scores were re-run or recomputed.

**Thresholds (script defaults, unchanged).** alpha 0.05, near-miss 0.10. beats_null_both = empirical p < 0.05 in both all-donor and healthy-only scoring; near_miss = both p < 0.10 otherwise; passes_bh = BH q < 0.05 in both scorings. Pre-specified mode only, each TF once per cell type.

**Result.** 26 simulated hubs (29 hub pairs, 3 absent from the base GRN: fibroblast CHD1, FHL2, pericyte GATA6). Shortlisted 4: SMC TCF7L2 (KO), SMC ELF1 (KO), cardiomyocyte NFIA (OE) beat the null in both scorings (p<0.05); SMC THRB (KO) is a near miss (p 0.059 / 0.050). **0 pass BH.** SMC NFIA (KO) is rank 5, not shortlisted.

**scGPT.** 3 hubs have scGPT p<0.10 in both scorings; **1 of the 4 shortlisted agrees** (THRB). TCF7L2 and NFIA do not (scGPT p 0.54/0.32 and 0.28/0.23); ELF1 only in healthy-only (0.158/0.050). scGPT did not change the shortlist; it shares donors, hubs and selection with CellOracle, so agreement is consistency, not replication. Across 26 hubs the two models' null percentiles are uncorrelated (rho -0.01).

**DGIdb.** Endpoint `https://dgidb.org/api/graphql`; the query worked (no failure). Cache `analysis_results/validation_cache/dgidb_cache.json`. Query dates in `dgidb_summary.csv`: TCF7L2 and ELF1 queried 2026-12-11 (this run); NFIA and THRB were answered from the existing cache (queried 2026-12-09 and 2026-12-10).
| gene | interactions | approved drugs | note |
|---|---|---|---|
| TCF7L2 | 6 | 6 | all ClinPGx, no interaction type or direction; not direct inhibitors as far as recorded |
| ELF1 | 0 | 0 | expected for a TF |
| NFIA | 0 | 0 | expected for a TF |
| THRB | 109 | 28 | approved drugs with a type are agonists (opposite of the predicted knockout); only inhibitory record is NH-3 (not approved) |
No candidate has an approved drug whose direction matches the predicted perturbation. Empty results for TFs are not evidence of undruggability.

**Stress genes.** No shortlisted candidate is flagged. Flagged hubs (all not shortlisted): pericyte FOS (KO; all-donor p 0.02, healthy p 0.63, and FOS is a known disease-driven regulon in this data), fibroblast FOS (OE), ATF3, FOSL2 (high only in healthy-only scoring). They may reflect dissection/handling artifacts and were not dropped silently: they are listed in the candidate table.

**Figure.** Dot grid `fig9_candidates.png` drawn (29 hub pairs <= 32). Note: `rf.fig_candidate_grid` merges on cell type names; this single-tissue run's hub table uses "cardiomyocytes" but the candidate table uses "heart cardiomyocytes", so the first draw showed 0 simulated. I passed an in-memory copy of the candidate table with the leading "heart " removed (the saved `candidate_table.csv` and the figure function are unchanged). The final figure shows 29 / 26 / 4 / 3 / 0.

**Limitations carried over.** Very few donors (2-8 per group; SMC 3 young / 2 old, pericyte old n=3, cardiomyocytes 4/8); no regulon passed FDR for age activity; pseudotime axes mostly do not follow age and are donor-structured (cardiomyocytes nearly donor-level); hubs were selected for age-associated activity so beating random TFs is partly selection; null TFs not matched on expression/out-degree; healthy-only scoring uses a network fitted on all donors (consistency, not replication); linear model with no feedback or protein effects; non-cell-type-specific hg19 promoter base GRN; 26 hubs tested and none survive BH. Several donors have diabetes or cardiomyopathy. Clock validation in the proposed cell types could not be confirmed; delivery and cell-model advice in the plan is my own reasoning.
