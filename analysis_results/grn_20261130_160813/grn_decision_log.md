# GRN / SCENIC (heart) decision log

**Inputs**: age markers from `analysis_results/de_markers_20261130_125238/` (43 markers, exploratory: almost nothing passed FDR). 13 heart donors (brain skipped). Young <50 (5), old >=50 (8); healthy = 39,40,44 vs 68,71,75. Donors with <20 cells in a cell type are left out of that cell type.
**Cell types run (9)**: cardiomyocytes, endocardial cells, endothelial cells, fibroblasts, macrophages, neurons, pericytes, smooth muscle cells, t/nk cells (>=2 donors per age group with >=20 cells, and they carry age markers). **Skipped**: lymphatic cells, mast cells, adipocytes, b cells (too few donors/cells, no markers), unknown. Neurons (426 cells) and t/nk (1,227) are small: weak.

## Matrices (log-normalized X, gene symbols, genes sharing a symbol summed, Ensembl-only genes dropped)
Cap per donor = max(200, lower quartile of donor cell counts), random sampling seed 0. Filter: genes in >=10% of cells, TFs >=5%, all 43 age markers kept. Cell index `<sample>_<barcode>`; cell->sample tables in `scenic_input/*_cells.csv`.

| cell type | cells x genes | donors | cap | largest/smallest donor | regulons (>=10 targets) | run time (min) |
|---|---|---|---|---|---|---|
| cardiomyocytes | 6115 x 5567 | 13 | 527 | 2.9 | 194 (148) | 14.2 |
| endocardial cells | 2382 x 4544 | 13 | 200 | 3.6 | 224 (169) | 8.7 |
| endothelial cells | 6672 x 3380 | 13 | 587 | 3.9 | 156 (113) | 6.7 |
| fibroblasts | 8270 x 4227 | 13 | 656 | 1.3 | 168 (125) | 10.2 |
| macrophages | 5983 x 4036 | 13 | 482 | 1.4 | 162 (133) | 9.4 |
| neurons | 426 x 3225 | 9 | 200 | 4.8 | 155 (136) | 6.0 |
| pericytes | 2547 x 2910 | 13 | 214 | 2.4 | 162 (129) | 6.5 |
| smooth muscle cells | 932 x 3420 | 8 | 200 | 3.4 | 164 (141) | 6.7 |
| t/nk cells | 1227 x 3000 | 11 | 200 | 7.1 | 134 (113) | 6.2 |

## Settings
GRNBoost2 seed 0 (8 workers) for all; cardiomyocytes also re-run with seed 1 (`cardiomyocytes_seed1`, new name so the network was rebuilt; 14.4 min). Tests use regulons with >=10 targets: donor-level mean AUCell, Welch t-test + Mann-Whitney, BH within cell type, Spearman with age; all donors and healthy only. Fisher overlap: regulon targets vs that cell type's up/down age markers, background = genes in the cell type matrix. Hub = Fisher p<0.05, or >=2 markers, or top-10%-size regulon with nominal activity change (t or Spearman p<0.05). All nominal, not FDR-controlled.

## Seed stability (cardiomyocytes)
Regulons: 194 (seed 0) vs 192 (seed 1), 132 shared; with >=10 targets 148 vs 142, 103 shared. Median target overlap (Jaccard) of shared regulons is only 0.18. Of 10 regulons with age p<0.05 in seed 0, 7 in seed 1, only 3 in both (MZF1, NFIX, USF2). TBX5, HAND2, MEF2A, GATA6 regulons found with both seeds; NKX2-5 only with seed 0.

## Results
- Known TFs found: cardiomyocytes TBX5/NKX2-5/HAND2/MEF2A/GATA6/IRX4; endothelial ERG/SOX17/FLI1/NR2F2/GATA2; fibroblasts EBF1/NFIA/NFIB (no TCF21); macrophages SPI1/MAF/IKZF1; t/nk RUNX3/TBX21/ETS1/TCF7. GATA4 was below the expression filter. Upstream looks sane.
- Regulon activity vs age: only ZNF429 and ZNF718 in smooth muscle cells pass FDR<0.1 on all donors (down in old; 4 vs 4 donors; ZNF429 also p=0.01 in healthy). Smooth muscle THRB(+) is up in old on all and healthy donors (leave-one-donor-out p<0.06). Cardiomyocyte IRX4(+) rises with age (10 targets, not stable across seeds; young donors 9 and 27 are diseased). Counts at p<0.05 are near chance for most cell types.
- Hub TFs (15 rows in `hub_tfs.csv`): pericytes (ZBTB43, RARB, EP300, GABPB1, FOXO3, ZBTB20, NR3C1), macrophages (E2F3, FLI1, ELF2), smooth muscle (THRB, CREM, FOXJ3), neurons YY1, endocardial ZNF133. No Fisher FDR <1: each regulon holds at most 2 age markers. Cardiomyocyte regulons hold 0-1 markers, so no hub there.

## Re-runs / caveats
Only the cardiomyocyte seed-1 re-run (stability). Age is confounded with disease (young donors 9, 27 are DCM/diabetes; most old donors diseased); healthy contrast is 3 vs 3. Only 43 exploratory age markers, so overlap tests have almost no power.