# Perturbation (CellOracle) decision log

**Inputs.** Pseudotime `analysis_results/pseudotime_20261211_022355` (log read); GRN `analysis_results/grn_20261211_011432` (log read, `hub_tfs.csv`, `regulons_<tag>.csv`). Output: `analysis_results/perturbation_20261211_023734`. Pipeline run 20261211_004759. Inputs were not modified.
**Software.** CellOracle 0.18.0 in `.venv-celloracle`; base GRN = `hg19_gimmemotifsv5_fpr2` human promoter GRN (not cell-type specific, no ATAC). Fixed runners `run_celloracle.py` and `summarize_perturbation.py`, unchanged.
**Settings.** `--gene-set hubs_targets` (HVGs + hub TFs + regulon targets, rebuilt from processed h5ad, HVG counts matched), n-null 100 (seed 0), n_pcs 50, KNN k 30, bagging ridge alpha 10, 20 bagging, 3 propagation steps, n-jobs 8. `--exclude-samples Sample_1941` (heart, age 9, from pseudotime `excluded_samples.txt`). Age groups taken as recorded in the pseudotime h5ads (heart young < 53 <= old; 4 young / 8 old donors, 3 healthy young / 3 healthy old); not reassigned, root (Sample_1939) not touched. Pre-specified mode = KO if `up_with_age`, OE if `down_with_age`.
**Tissues.** Brain and heart in scope, analysed separately.
**Cell types.**
- Run (6, heart): cardiomyocytes (2 hubs, 2 simulated), endothelial (4/3), fibroblasts (7/7), macrophages (6/6), pericytes (8/7), smooth muscle (17/16). 41 hub TFs simulated.
- Skipped, brain (all): pseudotime stage skipped brain (only 1 healthy young donor, needs >=2), so there are no pseudotime h5ads. Brain hubs exist in hub_tfs.csv but were not simulated.
- Skipped, heart endocardial cells: has a pseudotime h5ad but no rows in hub_tfs.csv ("no hub TFs").
- Other heart types: skipped in pseudotime (not GRN types or failed donor rule).
**Skipped hub TFs (all "absent from CellOracle human promoter base GRN"):** GATA6 (endothelial), CHD1 (pericytes), ZNF44 (SMC). None were dropped for missing expression or no old-group links.
**Failures.** None. The first fibroblast run was interrupted by my own kernel timeout (not a runner error); its log was overwritten by a clean re-run with identical settings. Cardiomyocytes had only 95 eligible null TFs (pericytes 98), so their minimum p is a little above 0.01.
**Results (exploratory; each TF counted once, in pre-specified mode; KO/OE effect correlation is about -1 everywhere, so they are not independent).**
- Cardiomyocytes: both hubs (NRF1, POU2F1) have negative reversal cosine (null percentile 7-11 %, all donors; worse in healthy).
- Endothelial, macrophages: no hub beyond the null (best p 0.18 and 0.15).
- Fibroblasts: FOS p=0.010 all donors but wrong sign / 12th percentile in healthy-only. Pericytes: ZBTB7C (p=0.02) and FOS (p=0.04) all donors only, healthy-only percentiles 45 and 61.
- Smooth muscle: KLF7 (p=0.010), THRB, MAFK, KLF12 (p=0.02), KLF3 (p=0.03/0.04 healthy) beat random TFs in both all-donor and healthy-only scoring (percentiles 97-100). These are all KO of TFs whose activity rises with age. Across-type BH is 0.14-0.17 (not significant).
- No cell type-wide result survives BH across all hubs (min 0.138).
**Limitations.** Small donor count (12 heart donors, 3+3 healthy), weak age signals, nominal hubs (no regulon BH-significant in GRN stage). Hubs chosen by age-associated activity and their targets added to the gene space, so beating random TFs is partly selection; null TFs not matched on expression/out-degree (recorded in null scores). Healthy-only score uses the network fitted on all donors. SMC pseudotime root is unstable and pseudotime mostly orders donors; Palantir coordinate not used as an aging score. Base GRN is generic, linear model, KO/OE mirror images, no feedback/protein effects. These are computational hypotheses, not evidence of rejuvenation; not experimental perturbations. Empirical p is relative to random TFs in the same model.
**Outputs.** celloracle_<tag>.log, fit summary, scores, gene effects, skipped, null scores, vs_null, null png per type; `perturbation_summary.csv` and 3 plots; `fig8_null_<tag>.png` for the six types (viewed).
