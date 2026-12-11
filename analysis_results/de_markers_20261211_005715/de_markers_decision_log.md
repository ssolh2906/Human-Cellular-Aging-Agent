# DE markers decision log (brain + heart)

Trees: `analysis/bubbletree_20261211_005548` (from bubbletree log of run 20261211_004759; age groups from `analysis_results/bubbletree_20261211_005533/age_groups.csv`). 20 trees, 20 processed files, none missing. Output: `analysis_results/de_markers_20261211_005715`.

## Cell type labels
- Each bubble scored per marker set = mean fraction of cells expressing the markers (processed X>0). Label = top set if score >= 0.30 and ahead of the 2nd set by >= 0.10 (heart 0.05); otherwise `unknown`. Checked with `bt.find_profile` / tree plots on a few markers (TNNT2, DCN).
- Heart: cardiomyocyte markers are ambient in every bubble, so cardiomyocytes = mean log-expression of TNNT2/MYH6/MYH7/ACTC1/TTN/RYR2/MYL7 >= 2.0 (clear gap to 1.6 and below). Endocardial = NPR3/PCDH15/SMOC1 >= 0.4 (other endothelial bubbles <= 0.12). Other endothelial bubbles = `endothelial cells` (not in the metadata list, but clearly separate). Heart `neurons` = small NRXN1/PLP1/S100B bubbles (probably Schwann/glia-like, tiny).
- Brain: metadata "gila cells" read as `oligodendrocytes` (MBP/PLP1/MOBP...). No B/T cells were found in brain.
- Markers missing from a sample's gene list are skipped (need >=2 per set).
- Result: heart 8 of 169 bubbles unknown, 10 flagged (no clear markers, tiny bubble <20 cells, ambiguous T/NK). Brain 11 of 83 unknown (3098 cells; mostly low-count 500-900 UMI, no markers = ambient/low quality), 14 flagged (also 4 labelled neuron bubbles with mito >=3%, kept). Unknown bubbles are excluded from pseudobulk. See `celltype_labels.csv` (flag column). `obs['cell_type']` written into the processed h5ad files.
- Not re-clustered. Possible mixing not checked in detail: macrophage/monocyte bubbles (no separate monocyte label), T vs NK in heart.

## Comparisons
- Healthy donors: heart normal young 3 (39,40,44) vs old 3 (68,71,75); brain healthy young **1** (34) vs old 3 (61,64,68). Brain young group is 2/3 MS, so age and MS are mixed; brain healthy-only models are impossible (need >=2 per group) and were skipped.
- Pseudobulk = sum of raw counts over all bubbles of a cell type per donor; sample x cell type < 20 cells dropped (2 dropped: 1933 and 1935 heart neurons, 10 and 16 cells). Genes limited to those present in every donor of the tissue (heart 13,956; brain 19,384), then total counts >= 10.
- Run (all donors / healthy only), donors young vs old:
  - heart: cardiomyocytes, endocardial, endothelial, fibroblasts, macrophages, pericytes: 5v8 / 3v3. Smooth muscle 4v4 / 3v3. Neurons 5v4 / 3v2. Lymphatic 2v5 (all only). Mast cells 3v3 (all only). T cells 3v3 (all only).
  - brain: astrocytes 3v4, neurons 3v4, oligodendrocytes 3v4, OPC 3v3, phagocytes 3v2 (all only).
  - Skipped: heart adipocytes (0 young), NK cells (1 young); brain endothelial (0 old). Healthy-only skipped where a group had <2 donors (see above).

## Method
PyDESeq2 `~age_group`, contrast old vs young, default size factors/Wald, BH padj. Separate model for healthy donors. Per tissue only, tissues never pooled. Sex, disease and chemistry not in the model (too few donors).
Listed marker genes: padj < 0.05 (all or healthy model), or nominal p < 0.01 and |log2FC| >= 0.5 in a cell type, then kept if padj<0.05 or found in >=2 cell types (same direction) or in a functional category. Category by known gene function (regex/name lists, hand-fixed some mismatches). `holds_healthy` = same direction and p<0.05 in the healthy model. Continuous age: Spearman of log2 donor CPM vs age p<0.05, same direction. `single_donor_driven` = group difference changes sign when any one donor is left out. `robust` = in >=2 cell types, holds in healthy, continuous-age supported, not Y/X-linked, not single-donor, best padj < 0.25, and (checked) the sign survives dropping any one disease group.

## Markers (`age_markers.csv`; robust count in brackets)
| tissue | dir | category | n (robust) | examples |
|---|---|---|---|---|
| brain | down | inflammation/SASP | 12 (0) | HLA-E, C1QB, HLA-DPA3, IFI16 |
| brain | down | metabolism/OXPHOS | 22 (0) | SCD, MT-ND2, MT-ATP6, ENO2 |
| brain | down | other | 39 (0) | RPS26, NSFP1, TUBA1A, CAMK2N1 |
| brain | down | proteostasis | 6 (0) | TRIM44, CTSB, LAMP2, DNAJA1 |
| brain | down | senescence | 1 (0) | IGFBP5 |
| brain | down | stress/dysfunction | 5 (0) | GPX4, ATF4, APOE, GADD45A |
| brain | up | inflammation/SASP | 2 (0) | TNFAIP6, IFI35 |
| brain | up | metabolism/OXPHOS | 1 (0) | LPL |
| brain | up | other | 14 (0) | ARL17B, AC103810.1, AC126544.1, KANSL1 |
| heart | down | inflammation/SASP | 11 (0) | HLA-DRB5, CCL21, CCL2, TNFSF8 |
| heart | down | metabolism/OXPHOS | 7 (0) | CD36, COQ10A, ACADVL, NDUFA4L2 |
| heart | down | other | 32 (6) | FTL, CCDC144A, LRFN5, CCDC85B |
| heart | down | proteostasis | 3 (0) | FKBP10, DNAJC15, DDIT4 |
| heart | down | senescence | 1 (0) | SERPINE1 |
| heart | down | stress/dysfunction | 11 (1) | SOCS2, COL1A2, FN1, COL1A1 |
| heart | up | inflammation/SASP | 11 (1) | IL6R, TNFRSF19, NFKBID, VCAM1 |
| heart | up | metabolism/OXPHOS | 2 (0) | CS, ENO2 |
| heart | up | other | 80 (16) | PTCHD4, MIR34AHG, ARHGEF28, NPNT |
| heart | up | proteostasis | 2 (0) | SESN3, CTSZ |
| heart | up | senescence | 1 (0) | ZMAT3 |
| heart | up | stress/dysfunction | 10 (0) | NR4A3, ATF3, FOSL2, CD44 |

- Hardly anything passes padj < 0.05 (a few to ~40 genes per cell type, mostly in healthy heart smooth muscle/pericytes), so most hits are nominal. Brain has no robust gene because healthy-only is not testable.
- Senescence/SASP genes asked for: CDKN1A down in heart macrophages (p=0.04, padj 1), CDKN2A, IL6, CXCL8 not hit. B2M and HLA genes are *lower* in old brain (astrocytes, neurons, OPC), probably because 2 of 3 young brain donors have MS (inflammation). MT genes (MT-ATP6, MT-ND1) lower in old brain astro/oligo (nominal). Heart has no consistent OXPHOS or chaperone drop.

## Re-runs / checks
- Labelling re-run twice: first score ranked cardiomyocyte ambient genes as top in many bubbles and gave wrong labels (e.g. big pericyte/cardiomyocyte mix-ups); replaced by the expression rule above. A bug (adipocyte score NaN when its genes are missing from a sample's gene list) was fixed by requiring >=2 markers.
- Figures: fig3 uses the fixed palette, so brain types other than endothelial show as "other"; a full-type plot is `composition_brain_all_types.png`. The top-gene plots show some top genes driven by 2-3 donors (e.g. cardiomyocyte ASB9, PRUNE2); many top brain genes are lncRNA (AC...) with large differences between young MS and old donors.
