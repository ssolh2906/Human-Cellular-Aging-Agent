# GRN (pySCENIC) decision log, brain
de_markers folder: `analysis_results/de_markers_20261211_071939` (log read: markers are exploratory, almost none pass FDR; per-cell-type marker = row of age_markers.csv listing that cell type). Brain only, 7 donors (3 young: 3443, 3447 MS, 3458 healthy; 4 old: 3444 MS, 3450/3455/3460 healthy). Age cut 50 (age_groups.csv).
Cell types run: astrocytes, neurons, OPC, oligodendrocytes, phagocytes (>=2 donors/group with >=20 cells, carry markers; phagocytes have 2 young, both MS). Skipped: endothelial cells (1 donor, 52 cells), unknown.
Seed 0 (GRNBoost2, `--workers 8`). Matrix: log-normalized X, symbols, ENSG-only genes dropped, duplicate symbols summed, genes missing in a donor file = 0, genes in >=5% of cells (10% for neurons) plus all age markers of that cell type (all were present) and TFs passing the filter. Cells sampled per donor with fixed seed (rng 0).

| cell type | cells x genes | cap/donor | largest/smallest donor | min gene frac | regulons (all / >=10 targets) | SCENIC run time |
|---|---|---|---|---|---|---|
| astrocytes | 1782 x 5934 | 270 | 1.2 | 0.05 | 142 / 119 | 7.6 min |
| neurons | 4200 x 6683 | 600 | 1.0 | 0.1 | 121 / 91 | 15.0 min |
| oligodendrocyte progenitor cells | 1263 x 5786 | 200 | 2.2 | 0.05 | 123 / 106 | 7.5 min |
| oligodendrocytes | 3102 x 3573 | 500 | 4.9 | 0.05 | 80 / 73 | 7.0 min |
| phagocytes | 664 x 3763 | 200 | 4.3 | 0.05 | 101 / 96 | 5.1 min |

Oligodendrocytes: donor 3458 has only 102 cells, so ratio 4.9; OPC donor 3444 has 89 and phagocytes ratio 4.3 (small donors, cap at the floor of 200).
Seed stability (astrocytes, seed 1, name `brain_astrocytes_seed1`): 142 vs 141 regulons, 101 found in both (all regulons); with >=10 targets 85 of 119 / 125 shared. Median target-set Jaccard of shared regulons is only 0.21, so target lists are unstable; TF-level calls are more reliable than exact targets.
Tests: regulons with >=10 targets; mean AUCell per donor; Welch t-test (old vs young), Mann-Whitney, Spearman vs age; all donors and healthy only (healthy = 1 young + 3 old, phagocytes 0 young, so healthy-only tests are very weak; its rho is based on 4 points). BH within cell type/test. Fisher: regulon targets vs up+down markers of that cell type, background = genes in that cell type matrix.
Hub rule: padj_overlap<0.1, or (overlap p<0.05 and >=3 markers), or (activity change and >=3 markers). `hub_basis` column says which. 11 hubs.
Re-runs: neurons and oligodendrocytes first built with cap 1108 / 1021 (10,000+ genes, ratio 10 for oligodendrocytes); rebuilt with caps 600 / 500 (neurons also 10% gene filter) to keep run time and donor balance. Astrocytes seed 1 for stability. No SCENIC failures.
Caveats: no regulon activity or age-effect survives BH (min padj 0.46). Only nominal hits. FOS/JUN/JUND/ATF2 regulons look like stress/immediate-early genes and are driven by the single healthy young donor (3458); MS and age are mixed. SOX10, OLIG2 are absent from the processed data, so oligodendrocyte-lineage TFs can't be checked there (OPC has SOX4/6/8/13, ASCL1; phagocytes SPI1, IRF8, RUNX1; astrocytes NFIA/B/X, SOX6, TCF7L2; neurons SATB2, MEF2A, ETV1).
