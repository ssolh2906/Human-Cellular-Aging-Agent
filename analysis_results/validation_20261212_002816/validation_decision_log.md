# Validation decision log (heart; proposal stage, no new simulation)

**Perturbation run used:** `analysis_results/perturbation_20261211_233155` (read its decision log first; not modified). **scGPT folder used:** `analysis_results/scgpt_20261212_000405` (its decision log read). Pipeline run 20261211_084736. Output folder `analysis_results/validation_20261212_002816`.

## Thresholds (unchanged script defaults)
Shortlist = pre-specified mode only, same sign all-donor and healthy-only, and either empirical p<=0.05 in both scorings (`beats_null_both`) or p<0.10 in both (`near_miss`). BH q<0.05 is reported (`passes_bh`) but is not required. No thresholds were changed.

## Result
- 26 hub TFs simulated (29 hub pairs; CHD1, FHL2, GATA6 absent from the base GRN, skipped by the perturbation stage).
- **5 shortlisted:** 3 with p<=0.05 in both scorings (SMC TCF7L2, ELF1, THRB, all KO) and 2 near misses (cardiomyocyte NFIA OE, pericyte CREB3L2 KO). **0 pass BH** (best q 0.086, TCF7L2 all-donor; healthy-only q 0.17). Everything is exploratory.
- Why: these were the only candidates with same-sign, low empirical p in both scorings. Candidates significant in only one scoring or with opposite sign (e.g. fibroblast KLF9, MEIS1) were not shortlisted.
- **scGPT** (same hubs, donors, selection; consistency not replication): agrees (p<0.10 in both scorings, `scgpt_near`) with **1 of 5** shortlisted candidates (SMC THRB). It does not agree for TCF7L2, ELF1, NFIA; CREB3L2 has all-donor p 0.050 but healthy p 0.333.

## Stress-gene flag
Flagged hub TFs: fibroblast ATF3 (rank 12), fibroblast FOSL2 (19), pericyte FOS (23), fibroblast FOS (26). None was shortlisted, so no plan section exists for them. Their age signals may be dissection/handling artifacts. Pericyte FOS KO was all-donor only (p 0.03; healthy-only ~0); fibroblast FOS OE and FOSL2 KO were healthy-only only (p 0.02, 0.03; all-donor sign opposite). None of the five shortlisted TFs is flagged.

## DGIdb
Endpoint `https://dgidb.org/api/graphql`; query run 2026-12-12 (system date); cache `analysis_results/validation_cache/dgidb_cache.json`. The query succeeded. Only CREB3L2 was queried live this time; the other four came from the cache written by earlier runs (their original query dates are not recorded here).
| gene | interactions | approved drugs | note |
|---|---|---|---|
| TCF7L2 | 6 | 6 | ClinPGx pharmacogenomic links, no directionality; not usable as modulators |
| ELF1 | 0 | 0 | expected for a TF |
| THRB | 109 | 28 | 15 ACTIVATING (agonists, wrong direction for KO), 1 INHIBITORY (NH-3, not approved), 93 undirected |
| NFIA | 0 | 0 | expected for a TF |
| CREB3L2 | 0 | 0 | expected for a TF |
Empty results do not mean a gene is undruggable. Suggestions for CRISPRi/CRISPRa/RNAi/mRNA are my own reasoning, not DGIdb records.

## Figure
Drew the **dot grid** `fig9_candidates.png` (29 hub pairs <= 32). Counts: 29 hubs, 26 simulated, 5 p<0.10 both, 3 p<0.05 both, 0 BH. Technical note: `candidate_table.csv` carries cell types as "heart <type>" while `hub_tfs.csv` uses bare names (single-tissue run), so a direct call showed 0 simulated. I passed a copy of the table with the "heart " prefix removed to `rf.fig_candidate_grid` (the CSV on disk is unchanged; figure code not edited). Figure viewed.

## Limitations carried over
Few donors (3 healthy per age group; SMC 2 old, pericytes 3/4); weak age signals (no regulon passed FDR in the GRN stage; most pseudotime axes do not follow age); hubs chosen for age activity with their targets added to the gene space; null TFs not matched on expression or out-degree; linear model with KO/OE mirror images; generic hg19 promoter base GRN, no matched ATAC; no feedback or protein effects; all-donor and healthy-only scores share one network fitted on all donors; empirical p floor 0.0099; healthy-only GRN activity held only for THRB among shortlisted. Heart donors include diabetes and cardiomyopathy cases. Clock validity in the proposed cultured cell types could not be confirmed. The plan is an untested proposal for a person to review.
