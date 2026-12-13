# Validation decision log (brain) - proposal stage, nothing tested

## Inputs
- Perturbation run used: `analysis_results/perturbation_20261211_082549` (read-only; its decision log was read first). GRN folder for hubs: `analysis_results/grn_20261211_072447` (`hub_tfs.csv`).
- scGPT: folder `analysis_results/scgpt_20261211_150758` exists but **scGPT did not run**: all four brain cell types failed (TypeError in `run_scgpt.py`, categorical `symbol` fillna) and `scgpt_summary.csv` is empty. `prioritize_candidates.py --scgpt-dir` crashed on the empty file, so I re-ran it without `--scgpt-dir`. No scgpt_* columns; scGPT agrees with 0 of 6 shortlisted candidates only in the sense that there is no result. Re-run the scgpt stage after fixing the script if a second model view is wanted.
- Tissue: brain only (7 donors; 3 young, 4 old; 3 MS; only 1 young healthy donor).

## Thresholds (defaults, unchanged)
- beats_null_both: empirical p < 0.05 in both all-donor and healthy-only scoring. near_miss: both p < 0.10 but not beating. passes_bh: BH q < 0.05 in both scorings (all-types BH). Shortlist = beats_null_both or near_miss.

## Result
- 10 hub pairs simulated of 11 (phagocytes SKI not simulated upstream). **6 shortlisted** (all beat null in both scorings, 0 near-misses): OPC FOS, oligodendrocyte FOS, OPC ATF2, neuron KLF9, neuron MEF2D, neuron GABPA. All are over-expression. **0 pass BH** in both scorings (q 0.056-0.071 all-donor). Not shortlisted: astrocyte JUN (all p 0.136, healthy p 0.015), OPC NFIB, OPC JUND, oligodendrocyte ZBTB7A (wrong direction).
- Shortlist is exploratory: p values are relative to a small null (58-79 random TFs), the all/healthy scores come from one network, and hubs were selected for age-associated activity.
- Stress-gene flag among shortlisted: **FOS (OPC), FOS (oligodendrocytes), ATF2 (OPC)**. Not shortlisted but flagged: JUN, JUND. Each is discussed in the plan, not dropped. The GRN log says these signals are driven by the single young healthy donor.

## DGIdb
- Endpoint: https://dgidb.org/api/graphql. Cache: `analysis_results/validation_cache/dgidb_cache.json` (file written 2026-12-11 14:49). This run's script found all 5 genes already cached and made no new request, so the responses date from that earlier query; no failure occurred. `--refresh` was not used.
- Per gene (interactions / approved drugs): FOS 20 / 9; ATF2 6 / 3; KLF9 0 / 0; MEF2D 1 / 1 (metformin); GABPA 8 / 5.
- No interaction has an interaction type or directionality, so no drug could be matched to the predicted direction. Most records are NCI literature mentions or cytotoxic drugs; none is proposed. KLF9 empty is expected for a TF and is not evidence of undruggability.

## Figure
- Drew the **dot grid** (`fig9_candidates.png`): 11 (cell type, TF) hub pairs <= 32. Technical note: `rf.fig_candidate_grid` merges on cell-type names; the hub table has plain names ("neurons") while the candidate table has a "brain " prefix, so the first draw showed 0 simulated. I passed an in-memory copy of the candidate table with "brain " stripped; the saved `candidate_table.csv` is unchanged and the figure style was not touched. The final figure shows 11 hubs, 10 simulated, 6 at p<0.10 and p<0.05, 0 at BH q<0.05.

## Limitations carried over
- 7 donors, 1 young healthy donor; no age effect survives FDR in earlier stages; pseudotime does not follow age; MS and age are mixed.
- Cosine direction scores use a signature from the same donors; they are not significance tests.
- Null TFs are not matched on expression/out-degree; selection of hubs inflates beating the null; the best-of-both-modes nulls are weaker for several hubs (ATF2 healthy 0.35, FOS oligodendrocyte 0.12).
- Base GRN is hg19 promoter-only, not brain-specific; linear model; no feedback or protein effects.
- KO/OE are mirror images; all vs healthy-only is consistency, not replication.
- Clock validity in cultured glia/neurons could not be confirmed. Delivery and feasibility statements in the plan are my own reasoning.
- All outputs are computational hypotheses for a person to review; none validated.
