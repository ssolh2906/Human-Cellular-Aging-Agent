# Perturbation decision log (CellOracle, heart)
**Inputs:** pseudotime `analysis_results/pseudotime_20261211_232334` (pseudotime_heart_<type>.h5ad, excluded_samples.txt = Sample_1941, passed via --exclude-samples); GRN `analysis_results/grn_20261211_085941` (hub_tfs.csv, regulons_*.csv). Run 20261211_084736. Heart only (all 13 donors are heart, one study, 10x 5' v1). Age groups taken as recorded in the pseudotime h5ad (young <53 y, old >=53 y); not reassigned. Pseudotime root unchanged. Pseudotime coordinate not used as an aging score.
**Software:** CellOracle 0.18.0 in `.venv-celloracle`. Base GRN: CellOracle human promoter base GRN `hg19_gimmemotifsv5_fpr2` (not cell-type specific, no ATAC).
**Settings (fixed runner defaults):** gene set hubs_targets (HVG + hub TFs + their regulon targets, rebuilt from processed h5ad; HVG count check r=1.0 passed), 50 PCs, KNN k=30, ridge alpha 10, 20 bagging, 3 propagation steps, 8 jobs, 100 random non-hub null TFs (seed 0), KO + moderate OE. Primary test = pre-specified mode (KO if up_with_age, OE if down_with_age). KO and OE effects are near mirror images (correlation -0.97 to -1.00), so each TF counts once.
**Donors:** typically 4 young / 7-8 old (3 healthy young / 3 healthy old); pericytes 3 young / 4 old (3/2 healthy); SMC 3 young / 2 old (2/2 healthy). The healthy-only score still uses a network fitted on all donors.
**Cell types:** all 7 with hubs ran (exit 0). Skipped: neurons (pseudotime h5ad exists but hub_tfs.csv has no neuron rows: "no hub TFs"). No failures.
| cell type | hubs | simulated | skipped |
|---|---|---|---|
| cardiomyocytes | 1 | 1 | 0 |
| endocardial cells | 1 | 1 | 0 |
| endothelial cells | 1 | 1 | 0 |
| fibroblasts | 14 | 12 | CHD1, FHL2 (absent from base GRN) |
| macrophages | 1 | 1 | 0 |
| pericytes | 5 | 4 | GATA6 (absent from base GRN) |
| smooth muscle cells | 6 | 6 | 0 |
No candidate was skipped for missing expression or lack of old-model links. Skips are a model limitation, not a biological result.
**Outputs:** per-type files, perturbation_summary.csv + 3 plots, fig8_null_<tag>.png (7 figures, viewed).
## Results (exploratory; each TF once, pre-specified mode, cosine with young-old; null percentile vs 100 random TFs)
- Nominal p<=0.05 in BOTH all-donor and healthy-only scoring: SMC TCF7L2 KO (cos 0.60/0.62, p 0.010/0.030), SMC ELF1 KO (0.47/0.49, p 0.04/0.04), SMC THRB KO (0.46/0.48, p 0.04/0.04), cardiomyocyte NFIA OE (0.31/0.48; p 0.059/0.040, all-donor just above 0.05). SMC is the most consistent type, but it has only 2 old donors (2 healthy old), the weakest model.
- All-donor only: pericytes FOS KO and BHLHE40 KO (p 0.03; healthy-only near zero/ negative, so not consistent), macrophage ETS2 OE (p 0.03; healthy-only negative), fibroblast MEIS1 KO (p 0.01; healthy p 0.40), fibroblast KLF9 OE (all p 0.01; healthy cosine -0.44, opposite), fibroblast WT1 KO (p 0.05).
- Healthy-only only: fibroblast FOS OE, FOSL2 KO, FOXP1 KO (p 0.02-0.05; all-donor negative/near zero).
- Not distinguishable from random: endocardial SMAD1, endothelial FOXP1, pericyte CREB3L2/MITF, SMC NFIA/RARB/ETS2, fibroblast ATF3/BACH2/ELF2/FOXP2/MZF1/PBX1.
- After BH across all hubs the best are about 0.086 (fibroblast MEIS1, KLF9; SMC TCF7L2); nothing is below 0.05.
- Where all-donor and healthy scores disagree in sign (fibroblast, pericyte, macrophage TFs), the direction score is not robust.
## Limitations
Few donors (3 healthy per age group; SMC 2 old), weak age signals (no regulon passed FDR in GRN; most pseudotime axes do not follow age; unstable roots), hubs chosen for age activity and their targets added to the gene space (so beating random TFs is partly built in), null TFs not matched on expression or out-degree, linear model with KO/OE mirror images, hg19 promoter base GRN without matched ATAC, no feedback/protein effects. Empirical p is relative to random TFs in the same model; with 100 nulls the smallest p is 0.0099. Predictions are computational hypotheses, not evidence of rejuvenation and not experimental perturbations.
