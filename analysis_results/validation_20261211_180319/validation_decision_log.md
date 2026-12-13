# Validation decision log (brain) - PROPOSAL stage, nothing tested

## Inputs
- Perturbation run: `analysis_results/perturbation_20261211_082549` (decision log read first; folder not modified).
- scGPT folder: `analysis_results/scgpt_20261211_175420` (decision log read). scGPT ran; it agrees (p<0.10 in both scorings) with **1 of 6** shortlisted candidates (neurons MEF2D). It does not change the shortlist. Same hubs/donors/selection as CellOracle, so consistency only.
- Tissue: brain only. Donors: 7 (3 young, 4 old; 1 young healthy donor). No simulation re-run, no scores recomputed.

## Thresholds (unchanged from `prioritize_candidates.py` defaults)
- Shortlist: empirical p<0.05 against random TFs in both all-donor and healthy-only scoring, in the pre-specified mode (near-miss p<0.10 also reported). BH q<0.05 (within all hub types) is flagged as `passes_bh`.
- Result: 11 hub pairs in GRN, 10 simulated (phagocytes SKI not simulated upstream), **6 shortlisted** (all OE): OPC FOS, oligodendrocyte FOS, OPC ATF2, neuron KLF9, neuron MEF2D, neuron GABPA. 0 near-misses. **0 pass BH q<0.05** (all-donor q 0.056–0.071). Not shortlisted: astrocyte JUN (all-donor p 0.136), OPC NFIB, OPC JUND, oligodendrocyte ZBTB7A (wrong-sign cosine).
- Best-of-both nulls are lower for several candidates (per the perturbation log, e.g., oligodendrocyte FOS ~90, OPC ATF2 healthy ~66-99), so results depend on the mode choice. Each TF is counted once per cell type (FOS appears in two cell types, counted as two pairs).

## Stress-gene flag
- Flagged AND shortlisted: FOS (OPC), FOS (oligodendrocytes), ATF2 (OPC). Also flagged but not shortlisted: JUN (astrocytes), JUND (OPC). Discussed in each plan section: possible dissection artefact; driven by the single young healthy donor. Not dropped.

## DGIdb
- Endpoint: https://dgidb.org/api/graphql. The query script found all 5 genes already in the cache, so **no new request was made in this run**; cached query timestamps are 2026-12-10 (FOS) and 2026-12-11 08:45 UTC (others). Cache: `analysis_results/validation_cache/dgidb_cache.json`. The query did not fail.
- Per gene (interactions / approved drugs): FOS 20 / 9; ATF2 6 / 3; KLF9 0 / 0; MEF2D 1 / 1 (metformin); GABPA 8 / 5. All records are without interaction type or directionality, so no drug was matched to the predicted gain-of-function direction. An empty result for KLF9 is expected for a TF, not evidence of undruggability. Alternatives (CRISPRa, mRNA/LNP, upstream kinases) are my own reasoning, not DGIdb records.

## Figure
- Drew the **dot grid** `fig9_candidates.png` (11 hub pairs <= 32). Note: `rf.fig_candidate_grid` merges on `cell_type`; the hubs file uses unprefixed names ("neurons") while the candidate table has the tissue prefix ("brain neurons"), so the first draw showed 0 survivors. I passed an in-memory copy of the candidate table with the "brain " prefix stripped; `candidate_table.csv` on disk is unchanged. The figure style was not changed. In the figure all dots are one grey colour (as drawn by the function). The "p<0.10" row counts the shortlist.

## Limitations carried over
- 7 donors, 1 healthy young donor, MS and age mixed; no age effect survives FDR earlier; pseudotime does not follow age.
- Cosines are direction metrics on the same donors as the signature, not significance tests; empirical p is relative to random TFs only, null pool is small (58–79) and not matched on expression/out-degree; hubs selected for age-associated activity (selection bias).
- Healthy-only vs all-donor scores come from one network, so agreement is not replication; KO/OE are mirror images.
- Generic hg19 promoter base GRN, linear model, no feedback/protein effects. scGPT is zero-shot and in embedding space.
- Clock choices in the plan are not confirmed as validated in cultured brain cell types.
- These are computational hypotheses for bench testing, not validated and not evidence of rejuvenation. A person must review the plan before any lab work.
