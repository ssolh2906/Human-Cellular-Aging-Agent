# Validation decision log (Step 5, proposal stage; brain only)

## Inputs
- Perturbation run used: `analysis_results/perturbation_20261211_082549` (read-only; its decision log was read first). Output folder: `analysis_results/validation_20261211_084541`.
- scGPT folder: `analysis_results/scgpt_20261211_084103`. Its decision log was read. **All four cell-type runs failed** (TypeError in `load_counts`, categorical symbol column) and `scgpt_summary.csv` is empty. `prioritize_candidates.py --scgpt-dir` crashed on the empty file (EmptyDataError), so the script was run without `--scgpt-dir`. No scgpt_* columns; scGPT agrees with 0 of the shortlisted candidates only because it produced nothing. To fix: repair `run_scgpt.py` and re-run the scgpt stage, then re-run prioritize with `--scgpt-dir`.
- Tissue: brain only (7 donors: young 3443, 3447, 3458; old 3444, 3450, 3455, 3460; 3 are MS). Healthy-only scoring uses 1 young healthy donor.

## Thresholds (script defaults, not changed)
- alpha 0.05 (empirical p in both all-donor and healthy-only scoring = `beats_null_both`); near miss p<0.10 in both; BH q<0.05 in both = `passes_bh`. Shortlist = beats_null_both or near_miss.

## Result
- 10 simulated (cell type, TF) rows; 11 hub pairs in `hub_tfs.csv` (SKI in phagocytes was not simulated upstream).
- Shortlist: 6 rows / 5 unique genes: OPC FOS, oligodendrocyte FOS, OPC ATF2, neuron KLF9, neuron MEF2D, neuron GABPA. All over-expression (pre-specified mode). 0 near misses. **0 pass BH in both scorings** (q 0.048-0.071).
- Not shortlisted: astrocyte JUN (all-donor p 0.136, healthy p 0.015), OPC NFIB (KO), OPC JUND, oligodendrocyte ZBTB7A (negative cosine).
- Note: the perturbation decision log quotes some BH values (e.g. ATF2 0.025/0.05, KLF9 0.043) that differ from the `*_bh_all_types` columns in `perturbation_summary.csv` used here (ATF2 0.057/0.048, KLF9 0.057/0.048); the log values seem to be within-type BH. The summary-table values were used; either way no candidate is below 0.05 in both.
- Stress-gene flag (FOS/JUN/JUND/ATF families etc.): shortlisted FOS (OPC), FOS (oligodendrocytes), ATF2 (OPC). Not shortlisted but flagged: astrocyte JUN, OPC JUND. The perturbation log attributes FOS/JUN/JUND/ATF2 signals to the single young healthy donor. These are kept in the plan with an explicit caveat, not dropped.

## DGIdb
- Endpoint: https://dgidb.org/api/graphql. Query date 2026-12-11 (ATF2, KLF9, MEF2D, GABPA queried that day). **FOS was served from the existing cache entry dated 2026-12-10** (not re-queried). Cache: `analysis_results/validation_cache/dgidb_cache.json`. Query succeeded.
- Per gene (interactions / approved drugs): FOS 20 / 9; ATF2 6 / 3; KLF9 0 / 0; MEF2D 1 / 1 (metformin); GABPA 8 / 5.
- No interaction record has an interaction type or directionality, so no drug could be matched to the predicted over-expression direction. No drug is proposed. KLF9's empty result is the expected answer for a TF, not evidence it is undruggable.

## Figure
- Dot grid `fig9_candidates.png` (11 hub pairs <= 32). `rf.fig_candidate_grid` merges on cell_type without the "brain " prefix that the perturbation table uses, so the first draw showed 0 simulated. For the figure only, I passed a copy of the candidate table with the "brain " prefix removed; `candidate_table.csv` is unchanged. Figure style was not changed. Dot colours are all one grey in the output (not investigated).
- Counts: 11 hub pairs, 10 simulated, 6 at p<0.10 both, 6 at p<0.05 both, 0 at BH q<0.05 both.

## Limitations carried over
- 7 donors, 1 healthy young donor, MS and age mixed; no age effect survived FDR in earlier stages; pseudotime axis does not follow age.
- Cosine scores are not significance tests; the signature comes from the same donors; empirical p is relative to a small (58-79) unmatched random-TF null; hub selection partly explains beating the null.
- All-donor and healthy-only scores come from one network fitted on all donors (consistency, not replication). KO/OE are mirror images.
- Base GRN is hg19 promoter-only and not brain-specific; linear model, no feedback or protein effects.
- scGPT did not run, so there is no second model view.
- Clock validity in cultured brain cell types could not be confirmed. Feasibility and delivery notes are my own reasoning. Everything is an untested proposal for human review.
