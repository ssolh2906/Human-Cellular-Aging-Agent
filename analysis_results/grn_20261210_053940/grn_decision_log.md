# GRN (pySCENIC) decision log, heart only (pipeline run 20261210_052228)

**Inputs:** de_markers folder `analysis_results/de_markers_20261210_053159` (109 candidate age markers, mostly nominal only; the log was read). Age groups from `bubbletree_20261210_053010/age_groups.csv` (young <50, old >=50). Brain skipped. Healthy = disease_status `normal` (3 young, 3 old).

## Cell types
Run: cardiomyocytes, fibroblasts, endocardial cells, macrophages, pericytes (>=5 young and >=8 old donors with >=20 cells, and age markers).
Skipped: smooth muscle cells (1,314 cells, donors mostly <90 cells, cap would be <200), t cells (4 markers, tiny donors), neurons (478 cells, donors ~20-100), lymphatic and mast cells (no healthy comparison, no markers listed), adipocytes, monocytes (1 donor per group), unknown.

## Matrices (log-normalized X, gene symbols, ENSG-only symbols dropped, duplicate symbols summed)
Gene filter: expressed in >=10% of cells, TFs kept at >=5%, all age markers kept. A gene absent from one donor's processed file counts as 0 for that donor. Cap per donor = lower quartile of donor cell counts (min 200), random with seed 0.
| cell type | cells x genes | cap/donor | largest/smallest donor | regulons (>=10 targets) | GRNBoost2 + cisTarget time |
|---|---|---|---|---|---|
| cardiomyocytes | 6309 x 5718 | 542 | 2.8 | 192 (144) | 901 s |
| fibroblasts | 8888 x 4324 | 717 | 1.4 | 173 (125) | 652 s |
| endocardial cells | 2382 x 4602 | 200 | 3.6 | 203 (162) | 528 s |
| macrophages | 5902 x 4115 | 482 | 1.8 | 166 (129) | 587 s |
| pericytes | 2399 x 2989 | 200 | 1.9 | 160 (133) | 395 s |

## Seeds / stability
GRNBoost2 seed 0 for all. Fibroblasts re-run with seed 1 (`fibroblasts_seed1`, 166 regulons): 105 of 125 (>=10 targets) seed-0 regulons are found again (137 in seed 1); median Jaccard of shared targets 0.33; the regulon-age Spearman rho agrees between seeds (r = 0.80). FOS, ATF3, FOSL2, EGR1, MEIS1, CREM, TCF21, EBF1 regulons found in both. Only fibroblasts checked.

## Analysis
Regulons >=10 targets; AUCell averaged per donor x cell type; Welch t-test old vs young and Spearman vs age, all donors (5/8) and healthy only (3/3); BH within cell type (columns `*_padj_*`). Overlap: Fisher (greater) of targets vs that cell type's age markers (up+down, markers listed for that cell type in age_markers.csv), universe = genes in the matrix; BH across regulons.
Hub rule (mine): (>=2 markers and nominal overlap p<0.05) OR (regulon in top 10% by size in the cell type and >=2 markers). `hub_reason` says which. 28 hub rows. Many are just large regulons; use `padj_overlap` to rank.

## Checks / re-runs
- The first pericyte run was killed by my own interrupt (SIGINT); re-launched with a detached process, adjacency was reused (no change in results).
- Known TFs found: MEF2C, HAND2, SRF (cardiomyocytes; GATA4 not expressed enough, TBX5/NKX2-5 had no regulon of >=10 targets), ERG/FLI1/ETS1/GATA2 (endocardial), TCF21/EBF1 (fibroblasts), SPI1/CEBPB/IRF8 (macrophages). So the networks look sensible.
- Donor-level plots viewed (`output/grn_top_regulons_donors.png`). Leave-one-donor-out and without the age-9 donor checked for top hits.
