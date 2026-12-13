# DE markers decision log (heart only, pipeline run 20261210_052228)
Trees: run_dir `/app/analysis/bubbletree_20261210_053023` (13 heart samples, brain skipped). qc: qc_20261210_052247; bubbletree: bubbletree_20261210_053010.

## Cell type labels
- Each bubble scored by marker sets (14 cell types from metadata) using the mean expression in the tree (`tree.expr`), z-scored over bubbles of the same tree; genes with mean expression < 0.05 were not allowed to count as positive (otherwise near-zero genes gave fake scores, e.g. adipocytes).
- Label = best score if >= 1.0 (b cells >= 1.5) and 0.3 ahead of the 2nd; else `unknown`. T and NK always scored together, so they are one `t cells` bubble (T/NK mixed, not split: 12 bubbles). Metadata "momocytes" read as monocytes. "endocardial cells" = the whole endothelial lineage (NPR3/SMOC1 plus VWF/PECAM1/PTPRB); I could not split vascular endothelium from endocardium.
- 184 bubbles: 32 unknown (11492 of 70724 cells); of these 23 flagged low-quality/ambient (below-median counts, no clear markers); 9 bubbles < 20 cells flagged. Several cardiomyocyte bubbles per donor are pooled.
- `obs['cell_type']` written into the heart processed files.

## Design check
Heart young (<50) 5 donors: 3 healthy (1940, 1945, 1950), 1939 diabetes (27), 1941 DCM (9). Old 8: 3 healthy (1931, 1943, 1946), 3 diabetes, 1 DCM, 1 DCM+diabetes. Disease is mixed into the old group (5/8) and the age-9 donor is far from all others. Sex: 1945/1943/1946 female, others mixed (XIST shows up as an age hit in lymphatic cells: sex, not age).

## Comparisons (donors young / old)
| cell type | all donors | healthy only | padj<0.05 all | padj<0.05 healthy |
|---|---|---|---|---|
| cardiomyocytes | 5 / 8 | 3 / 3 | 3 | 10 |
| endocardial cells | 5 / 8 | 3 / 3 | 0 | 2 |
| fibroblasts | 5 / 8 | 3 / 3 | 0 | 21 |
| lymphatic cells | 3 / 5 | not run (<2 per group) | 0 | - |
| macrophages | 5 / 8 | 3 / 3 | 1 | 19 |
| mast cells | 3 / 4 | not run (<2 per group) | 1 | - |
| neurons | 5 / 5 | 3 / 3 | 0 | 0 |
| pericytes | 5 / 8 | 3 / 3 | 0 | 13 |
| smooth muscle cells | 4 / 6 | 3 / 3 | 0 | 5 |
| t cells | 5 / 6 | 3 / 3 | 0 | 0 |

Skipped: adipocytes (1 young donor), monocytes (1/1 donors with >=20 cells), unknown bubbles. Dropped sample x cell type with < 20 cells: 8 (1933 t cells/lymphatic/neurons, 1935 neurons, 1940 monocytes/lymphatic, 1943 mast cells, 1950 mast cells). Healthy-only was not run for lymphatic and mast cells (only 1 healthy donor in a group).

## Method
PyDESeq2 `~age_group`, contrast old vs young, on summed raw counts per donor x cell type; genes with < 10 total counts dropped; healthy model fitted separately on 3 vs 3 donors. BH padj from PyDESeq2. No fall-back test.
Marker list (`age_markers.csv`) = per gene and direction: padj < 0.05 in any model/cell type, OR nominal p < 0.05 with |log2FC| >= 0.5 in both the all-donor and healthy model in >= 1 cell type (>= 2 cell types, or a known senescence/SASP/stress/metabolism/proteostasis gene). Checked: Spearman of log2 CPM vs age (all / healthy donors) in the best cell type, leave-one-donor-out sign, possible cardiomyocyte ambient RNA (ACTC1, MB, TNNC1... in non-cardiomyocytes). `robust_for_GRN` = holds in healthy-only, >= 2 cell types, age trend agrees, leave-one-out stable, not ambient. Most of these hits are nominal only (3-vs-3 donors, little power).

## Marker counts
| direction | category | n genes | robust | examples |
|---|---|---|---|---|
| down | inflammation/SASP | 5 | 1 | SOCS2, NFKBIA, CSF3R, TNFRSF11A |
| down | metabolism/OXPHOS | 5 | 0 | ACADVL, MT-CO2, MT-CYB, MT-ND3 |
| down | other | 30 | 10 | PER3, AFF3, CCDC144A, RANBP17 |
| down | proteostasis | 2 | 0 | CRYAB, FKBP4 |
| up | inflammation/SASP | 6 | 1 | AREG, PLA2G2A, TNFAIP8, IL6R |
| up | metabolism/OXPHOS | 3 | 1 | ALDH2, ETFB, NDUFA1 |
| up | other | 46 | 19 | FAM107B, ABCA6, PRUNE2, PCAT1 |
| up | proteostasis | 1 | 0 | FBXO32 |
| up | senescence | 2 | 0 | IGFBP5, CDKN2B |
| up | stress/dysfunction | 9 | 4 | NR4A3, NR4A1, NR4A2, NUPR1 |

Known genes: CDKN1A up with age only in healthy-only fibroblasts/cardiomyocytes (p 0.01-0.03), not in all donors; CDKN2A up (log2FC 1.5-2.2) but p > 0.09; IL6/CXCL8 not significant. B2M and HLA-A/B are not in the data (not in the processed gene list); HLA-DRB5 goes down. OXPHOS: MT-CO2/CYB/ND4L down in healthy fibroblasts only. No clear down-with-age proteostasis signal; CRYAB is up (and is a cardiomyocyte ambient gene).

## What I re-ran
- First labelling scored on raw z-scores; adipocyte and b-cell labels came from near-zero genes, so I added the expression floor and a higher b-cell cut. Cardiomyocyte genes in other cell types (ACTC1, MB, TNNC1, CRYAB) are likely ambient and are flagged, not counted as robust. Regex categories were checked by hand (e.g. CDKN3, ACTC1, COL4A1 set to `other`).
- Figures viewed: fig3, fig5 cardiomyocytes and lymphatic, fig4 fibroblasts; the others were drawn but not all viewed.
