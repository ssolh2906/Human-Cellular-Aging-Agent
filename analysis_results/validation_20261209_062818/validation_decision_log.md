# Validation decision log (Step 5)

**Status: proposal stage. Nothing was tested; no candidate is validated.**

- **Perturbation run used:** `analysis_results/perturbation_20261209_055540` (the run named for this pipeline run 20261209_021453; also the newest with `perturbation_summary.csv`). Its decision log was read first. The folder was not modified. GRN input for the funnel: `analysis_results/grn_20261209_022950/hub_tfs.csv`.
- **Output folder:** `analysis_results/validation_20261209_062818`.
- **Scripts (fixed):** `src/07_validation/prioritize_candidates.py` and `src/07_validation/query_dgidb.py`, default thresholds unchanged: alpha 0.05, near-miss 0.10. No new simulation, no re-scoring, no processed h5ad used.
- **Candidate counts:** 28 hub (cell type, TF) pairs in the GRN stage; 17 simulated (endocardial cells and macrophages had no run; CHD1 not in base GRN). Pre-specified mode only, each TF once per cell type. 2 have all-donor p<0.05 (fibroblast WT1, endothelial ATF3); 0 beat the null at p<0.05 in both scorings; 3 near misses (both p<0.10); **0 pass BH q<0.05** (smallest q 0.084).
- **Shortlist (3, why):** shortlist = beats null in both scorings OR near miss; all three are near misses.
  1. cardiomyocytes NFIA overexpression: all cos 0.210 p 0.059 q 0.295; healthy cos 0.332 p 0.040 q 0.224.
  2. fibroblasts FOSL2 knockout: all cos 0.153 p 0.069 q 0.295; healthy cos 0.507 p 0.010 q 0.168. **Stress gene.**
  3. fibroblasts WT1 knockout: all cos 0.287 p 0.010 q 0.084; healthy cos 0.332 p 0.099 q 0.264.
- **Not shortlisted, worth noting:** fibroblast ARNT KO (all p 0.109, healthy p 0.030) just misses; endothelial ATF3 KO has all-donor p 0.010 (q 0.084) but healthy-only cosine -0.05 (p 0.94), so it is inconsistent and is also a stress gene. Fibroblast FOS and EGR1, pericyte FOSL2 and JUNB, fibroblast NFIL3 and cardiomyocyte FOSL2 are stress-flagged but not shortlisted.
- **Stress-gene flag among shortlist:** FOSL2 (fibroblasts) only. WT1 is not flagged, but its regulon's age-up markers include NR4A1/2/3 and NFIL3. All stress-flagged hub rows (FOSL2 x3 cell types, JUNB, NFIL3, FOS, ATF3, EGR1) are in `candidate_table.csv` with `stress_gene = True`.
- **DGIdb:** endpoint `https://dgidb.org/api/graphql`. NFIA and WT1 were queried live on 2026-12-09 (06:28 UTC); FOSL2 was served from the cache (queried 2026-12-07). The query worked, with no failures. Cache: `analysis_results/validation_cache/dgidb_cache.json` (also holds older entries for other genes, not used here).

| gene | interactions | approved drugs |
|---|---|---|
| NFIA | 0 | 0 |
| FOSL2 | 0 | 0 |
| WT1 | 14 | 7 (cytarabine, daunorubicin liposomal, deferoxamine, DMSO, halofuginone, sirolimus, tretinoin) |

  Empty results for NFIA and FOSL2 are expected for TFs. WT1 records have no directionality and are cancer-related or general, so none is proposed as a perturbation.
- **Figure:** `fig9_funnel.png` (made with `rf.fig_candidate_funnel`, not restyled). Its bar labelled "shortlisted (both scorings)" counts the 3 near misses (both p<0.10), not hits at p<0.05; read it with the text above.
- **Limitations carried over:** few donors (5 young / 7 old, healthy 3 vs 3; cardiomyocytes 4/7); weak age signals (no regulon passed FDR; no pseudotime age test passed); pseudotime is not an aging score; hubs were selected for age activity and their targets added to the gene space, so beating random TFs is partly selection; null TFs not matched on expression/out-degree; smallest possible p about 0.01 (100 nulls); 17 hubs tested, nominal p unadjusted; healthy-only score uses a network fitted on all donors (consistency, not replication); KO and OE are mirror images of one linear model; generic hg19 promoter base GRN with no ATAC; tissue-fitted model, not cultured cells. Predictions are computational hypotheses and do not show rejuvenation.
- **Own reasoning, not checked here:** clocks and their validation in cell types, cell models, delivery routes, positive controls and literature recollections in `validation_plan.md`.
