# Human cellular aging: pipeline report

Run `20261211_004759`, built 2026-12-11 15:07. Every result here is exploratory: few donors, age overlaps with disease, and see each stage's log for what passed multiple-testing correction.

| Stage | Results folder | Source |
|---|---|---|
| qc | `analysis_results/qc_20261211_004818` | run |
| bubbletree | `analysis_results/bubbletree_20261211_005533` | run |
| de_markers | `analysis_results/de_markers_20261211_005715` | run |
| grn | `analysis_results/grn_20261211_011432` | run |
| pseudotime | `analysis_results/pseudotime_20261211_022355` | run |
| perturbation | `analysis_results/perturbation_20261211_023734` | run |
| scgpt | `analysis_results/scgpt_20261211_145134` | run |
| validation | `analysis_results/validation_20261211_150608` | run |

## 1. QC and normalization

_Cells kept per sample._ Folder: `analysis_results/qc_20261211_004818`

![fig2_qc_cells](figures/qc_fig2_qc_cells.png)

### Decision log (`qc_decision_log.md`)

#### QC decision log (brain + heart)

| sample | age | tissue | format | cells before | cells after | doublets | genes kept | thresholds (min genes / min counts / max mito %) | PCs (k) | status |
|---|---|---|---|---|---|---|---|---|---|---|
| Sample_1931 | 68 | heart | 10x 5' v1 | 8763 | 8745 | 18 | 16288 | 300 / 500 / 10.0 | 15 (20) | ok |
| Sample_3444 | 50 | brain | 10x 3' v2 | 6618 | 2289 | 10 | 21587 | 300 / 0 / 10.0 | 15 (15) | ok |
| Sample_1932 | 58 | heart | 10x 5' v1 | 5431 | 5413 | 18 | 16617 | 300 / 500 / 10.0 | 15 (20) | ok |
| Sample_1933 | 53 | heart | 10x 5' v1 | 1744 | 1741 | 3 | 14868 | 300 / 500 / 10.0 | 15 (15) | ok |
| Sample_1934 | 62 | heart | 10x 5' v1 | 3849 | 3847 | 2 | 15685 | 300 / 500 / 10.0 | 15 (15) | ok |
| Sample_1935 | 61 | heart | 10x 5' v1 | 2798 | 2797 | 1 | 15156 | 300 / 500 / 10.0 | 15 (15) | ok |
| Sample_1936 | 60 | heart | 10x 5' v1 | 3965 | 3960 | 5 | 15449 | 300 / 500 / 10.0 | 15 (15) | ok |
| Sample_1939 | 27 | heart | 10x 5' v1 | 11813 | 11781 | 29 | 16747 | 300 / 500 / 10.0 | 15 (20) | ok |
| Sample_1940 | 44 | heart | 10x 5' v1 | 3967 | 3965 | 2 | 15651 | 300 / 500 / 10.0 | 15 (15) | ok |
| Sample_1941 | 9 | heart | 10x 5' v1 | 5337 | 5334 | 3 | 16339 | 300 / 500 / 10.0 | 15 (20) | ok |
| Sample_1943 | 75 | heart | 10x 5' v1 | 5535 | 5530 | 5 | 16449 | 300 / 500 / 10.0 | 21 (20) | ok |
| Sample_1945 | 39 | heart | 10x 5' v1 | 5899 | 5895 | 3 | 15955 | 300 / 500 / 10.0 | 15 (20) | ok |
| Sample_1946 | 71 | heart | 10x 5' v1 | 8869 | 8859 | 10 | 16595 | 300 / 500 / 10.0 | 15 (20) | ok |
| Sample_1950 | 40 | heart | 10x 5' v1 | 2899 | 2895 | 4 | 15417 | 300 / 500 / 10.0 | 18 (15) | ok |
| Sample_3443 | 35 | brain | 10x 3' v2 | 24241 | 5877 | 2 | 22283 | 300 / 0 / 10.0 | 15 (20) | ok |
| Sample_3447 | 34 | brain | 10x 3' v2 | 80129 | 5344 | 1 | 23416 | 500 / 0 / 10.0 | 15 (20) | ok |
| Sample_3450 | 68 | brain | 10x 3' v2 | 74513 | 3838 | 78 | 23939 | 300 / 0 / 10.0 | 15 (15) | ok |
| Sample_3455 | 64 | brain | 10x 3' v2 | 35988 | 5446 | 132 | 22822 | 300 / 0 / 10.0 | 15 (20) | ok |
| Sample_3458 | 34 | brain | 10x 3' v2 | 24185 | 3745 | 27 | 23848 | 300 / 0 / 10.0 | 15 (15) | ok |
| Sample_3460 | 61 | brain | 10x 3' v2 | 47755 | 3963 | 1 | 20740 | 300 / 0 / 10.0 | 15 (15) | ok |

All 20 input files present (heart 13, brain 7); all kept. Genes: kept if detected in >=3 cells. HVG = 3000 (seurat flavour), PCA on HVGs only, X is log-normalized over all genes, raw counts in `layers['counts']`.

**Skipped / adapted**
- Heart samples were already filtered upstream (every cell has >=~900 counts, mito <5%, no empty droplets), so only a light safety filter was applied (>=300 genes, >=500 counts, mito <10%); it removed almost nothing. Heart mito is low (nuclei-like), so no raised mito cut-off was needed.
- All X were raw integer counts, none normalized or scaled. No existing obs annotation was changed.
- Brain files were raw droplets (median ~100 counts, big ambient/empty peak): cut at >=300 genes (valley in the log-genes histogram), mito <10%. Sample 3447 has a higher ambient peak (~170 genes), so used >=500 genes.

**Doublets:** Scrublet (random_state=0) on raw counts after the cell filter. Rates were 0.02-2.4%, none above 20%, so no histograms were needed. These are low for this kind of data, so Scrublet may be under-calling.

**Re-run:** the first run of 1931 and 3444 crashed on a numpy cross-product bug in my PC-picking code; fixed and re-ran those two (outputs overwritten). Nothing else re-run.

**PCs / neighbours:** number of PCs from an elbow rule on the variance-ratio curve (clipped to 15-40); most samples landed at 15 (1943: 21, 1950: 18). Neighbours 15 / 20 for <5000 / <20000 cells. UMAP random_state=0.

## 2. Clustering and young/old grouping

_Donors by age and disease, with the young/old split._ Folder: `analysis_results/bubbletree_20261211_005533`

![fig1_donors_brain](figures/bubbletree_fig1_donors_brain.png)

![fig1_donors_heart](figures/bubbletree_fig1_donors_heart.png)

### Decision log (`bubbletree_decision_log.md`)

#### Bubbletree decision log (brain + heart)

QC log used: `analysis_results/qc_20261211_004818/qc_decision_log.md` (all 20 samples ok).
Tree folder: `/app/analysis/bubbletree_20261211_005548`

##### Young/old grouping (per tissue, single age cut)
- heart (13 donors, 9-75 y): old if age >= 53 (young 9,27,39,40,44; old 53-75). Cut sits in the 44→53 gap, close to the median (58) so groups are 5 vs 8.
- brain (7 donors, 34-68 y): old if age >= 50 (young 34,34,35; old 50,61,64,68). Cut sits in the largest gap (35→50). Groups 3 vs 4.
- Caveats: tissue and disease overlap with age. Brain: 2 of 3 young donors are MS; the old group is 3 healthy + 1 MS (the 50-year-old), so healthy donors are mostly old. Heart: the youngest donor (9) has DCM and 27 has diabetes; young donors are mostly healthy/normal otherwise, old donors are mixed diabetes/DCM/normal. Age, disease and (for brain) sex are not separable here. Few donors per group; cuts are somewhat arbitrary.

##### Samples (Leiden igraph, random_state=0, on the existing neighbour graph)
| sample | age | tissue | age group | resolution | bubbles | largest bubble | status |
|---|---|---|---|---|---|---|---|
| Sample_3447 | 34 | brain | young | 0.5 | 13 | 28% | ok |
| Sample_3458 | 34 | brain | young | 0.5 | 13 | 23% | ok |
| Sample_3443 | 35 | brain | young | 0.5 | 10 | 26% | ok |
| Sample_3444 | 50 | brain | old | 0.5 | 11 | 30% | ok |
| Sample_3460 | 61 | brain | old | 0.5 | 10 | 46% | ok |
| Sample_3455 | 64 | brain | old | 0.5 | 14 | 33% | ok |
| Sample_3450 | 68 | brain | old | 0.5 | 12 | 32% | ok |
| Sample_1941 | 9 | heart | young | 0.5 | 13 | 19% | ok |
| Sample_1939 | 27 | heart | young | 0.5 | 16 | 22% | ok |
| Sample_1945 | 39 | heart | young | 0.5 | 11 | 29% | ok |
| Sample_1950 | 40 | heart | young | 0.5 | 15 | 26% | ok |
| Sample_1940 | 44 | heart | young | 0.5 | 12 | 22% | ok |
| Sample_1933 | 53 | heart | old | 0.5 | 10 | 19% | ok |
| Sample_1932 | 58 | heart | old | 0.5 | 15 | 24% | ok |
| Sample_1936 | 60 | heart | old | 0.5 | 10 | 19% | ok |
| Sample_1935 | 61 | heart | old | 0.5 | 15 | 20% | ok |
| Sample_1934 | 62 | heart | old | 0.5 | 12 | 18% | ok |
| Sample_1931 | 68 | heart | old | 0.5 | 11 | 21% | ok |
| Sample_1946 | 71 | heart | old | 0.5 | 13 | 30% | ok |
| Sample_1943 | 75 | heart | old | 0.5 | 16 | 15% | ok |

##### Re-runs
None needed. I tested resolutions 0.1-1.0 on 4 samples first and picked 0.5 for all (10-16 bubbles each, none under 10 cells except one 10-cell bubble in 1933). Sample_3460 has 46% of cells in one bubble (low-count cluster); left as is, as it is probably one dominant cell type, but not checked.

## 3. Cell types and young vs old DE

_Cell type composition, volcano plots, top genes per donor._ Folder: `analysis_results/de_markers_20261211_005715`

![fig3_celltype_composition_brain](figures/de_markers_fig3_celltype_composition_brain.png)

![fig3_celltype_composition_heart](figures/de_markers_fig3_celltype_composition_heart.png)

![fig4_volcano_brain_astrocytes](figures/de_markers_fig4_volcano_brain_astrocytes.png)

![fig4_volcano_brain_neurons](figures/de_markers_fig4_volcano_brain_neurons.png)

![fig4_volcano_brain_oligodendrocyte_progenitor_cells](figures/de_markers_fig4_volcano_brain_oligodendrocyte_progenitor_cells.png)

![fig4_volcano_brain_oligodendrocytes](figures/de_markers_fig4_volcano_brain_oligodendrocytes.png)

![fig4_volcano_brain_phagocytes](figures/de_markers_fig4_volcano_brain_phagocytes.png)

![fig4_volcano_heart_cardiomyocytes](figures/de_markers_fig4_volcano_heart_cardiomyocytes.png)

![fig4_volcano_heart_endocardial_cells](figures/de_markers_fig4_volcano_heart_endocardial_cells.png)

![fig4_volcano_heart_endothelial_cells](figures/de_markers_fig4_volcano_heart_endothelial_cells.png)

![fig4_volcano_heart_fibroblasts](figures/de_markers_fig4_volcano_heart_fibroblasts.png)

![fig4_volcano_heart_lymphatic_cells](figures/de_markers_fig4_volcano_heart_lymphatic_cells.png)

![fig4_volcano_heart_macrophages](figures/de_markers_fig4_volcano_heart_macrophages.png)

![fig4_volcano_heart_mast_cells](figures/de_markers_fig4_volcano_heart_mast_cells.png)

![fig4_volcano_heart_neurons](figures/de_markers_fig4_volcano_heart_neurons.png)

![fig4_volcano_heart_pericytes](figures/de_markers_fig4_volcano_heart_pericytes.png)

![fig4_volcano_heart_smooth_muscle_cells](figures/de_markers_fig4_volcano_heart_smooth_muscle_cells.png)

![fig4_volcano_heart_t_cells](figures/de_markers_fig4_volcano_heart_t_cells.png)

![fig5_genes_brain_astrocytes](figures/de_markers_fig5_genes_brain_astrocytes.png)

![fig5_genes_brain_neurons](figures/de_markers_fig5_genes_brain_neurons.png)

![fig5_genes_brain_oligodendrocyte_progenitor_cells](figures/de_markers_fig5_genes_brain_oligodendrocyte_progenitor_cells.png)

![fig5_genes_brain_oligodendrocytes](figures/de_markers_fig5_genes_brain_oligodendrocytes.png)

![fig5_genes_brain_phagocytes](figures/de_markers_fig5_genes_brain_phagocytes.png)

![fig5_genes_heart_cardiomyocytes](figures/de_markers_fig5_genes_heart_cardiomyocytes.png)

![fig5_genes_heart_endocardial_cells](figures/de_markers_fig5_genes_heart_endocardial_cells.png)

![fig5_genes_heart_endothelial_cells](figures/de_markers_fig5_genes_heart_endothelial_cells.png)

![fig5_genes_heart_fibroblasts](figures/de_markers_fig5_genes_heart_fibroblasts.png)

![fig5_genes_heart_lymphatic_cells](figures/de_markers_fig5_genes_heart_lymphatic_cells.png)

![fig5_genes_heart_macrophages](figures/de_markers_fig5_genes_heart_macrophages.png)

![fig5_genes_heart_mast_cells](figures/de_markers_fig5_genes_heart_mast_cells.png)

![fig5_genes_heart_neurons](figures/de_markers_fig5_genes_heart_neurons.png)

![fig5_genes_heart_pericytes](figures/de_markers_fig5_genes_heart_pericytes.png)

![fig5_genes_heart_smooth_muscle_cells](figures/de_markers_fig5_genes_heart_smooth_muscle_cells.png)

![fig5_genes_heart_t_cells](figures/de_markers_fig5_genes_heart_t_cells.png)

### Decision log (`de_markers_decision_log.md`)

#### DE markers decision log (brain + heart)

Trees: `analysis/bubbletree_20261211_005548` (from bubbletree log of run 20261211_004759; age groups from `analysis_results/bubbletree_20261211_005533/age_groups.csv`). 20 trees, 20 processed files, none missing. Output: `analysis_results/de_markers_20261211_005715`.

##### Cell type labels
- Each bubble scored per marker set = mean fraction of cells expressing the markers (processed X>0). Label = top set if score >= 0.30 and ahead of the 2nd set by >= 0.10 (heart 0.05); otherwise `unknown`. Checked with `bt.find_profile` / tree plots on a few markers (TNNT2, DCN).
- Heart: cardiomyocyte markers are ambient in every bubble, so cardiomyocytes = mean log-expression of TNNT2/MYH6/MYH7/ACTC1/TTN/RYR2/MYL7 >= 2.0 (clear gap to 1.6 and below). Endocardial = NPR3/PCDH15/SMOC1 >= 0.4 (other endothelial bubbles <= 0.12). Other endothelial bubbles = `endothelial cells` (not in the metadata list, but clearly separate). Heart `neurons` = small NRXN1/PLP1/S100B bubbles (probably Schwann/glia-like, tiny).
- Brain: metadata "gila cells" read as `oligodendrocytes` (MBP/PLP1/MOBP...). No B/T cells were found in brain.
- Markers missing from a sample's gene list are skipped (need >=2 per set).
- Result: heart 8 of 169 bubbles unknown, 10 flagged (no clear markers, tiny bubble <20 cells, ambiguous T/NK). Brain 11 of 83 unknown (3098 cells; mostly low-count 500-900 UMI, no markers = ambient/low quality), 14 flagged (also 4 labelled neuron bubbles with mito >=3%, kept). Unknown bubbles are excluded from pseudobulk. See `celltype_labels.csv` (flag column). `obs['cell_type']` written into the processed h5ad files.
- Not re-clustered. Possible mixing not checked in detail: macrophage/monocyte bubbles (no separate monocyte label), T vs NK in heart.

##### Comparisons
- Healthy donors: heart normal young 3 (39,40,44) vs old 3 (68,71,75); brain healthy young **1** (34) vs old 3 (61,64,68). Brain young group is 2/3 MS, so age and MS are mixed; brain healthy-only models are impossible (need >=2 per group) and were skipped.
- Pseudobulk = sum of raw counts over all bubbles of a cell type per donor; sample x cell type < 20 cells dropped (2 dropped: 1933 and 1935 heart neurons, 10 and 16 cells). Genes limited to those present in every donor of the tissue (heart 13,956; brain 19,384), then total counts >= 10.
- Run (all donors / healthy only), donors young vs old:
  - heart: cardiomyocytes, endocardial, endothelial, fibroblasts, macrophages, pericytes: 5v8 / 3v3. Smooth muscle 4v4 / 3v3. Neurons 5v4 / 3v2. Lymphatic 2v5 (all only). Mast cells 3v3 (all only). T cells 3v3 (all only).
  - brain: astrocytes 3v4, neurons 3v4, oligodendrocytes 3v4, OPC 3v3, phagocytes 3v2 (all only).
  - Skipped: heart adipocytes (0 young), NK cells (1 young); brain endothelial (0 old). Healthy-only skipped where a group had <2 donors (see above).

##### Method
PyDESeq2 `~age_group`, contrast old vs young, default size factors/Wald, BH padj. Separate model for healthy donors. Per tissue only, tissues never pooled. Sex, disease and chemistry not in the model (too few donors).
Listed marker genes: padj < 0.05 (all or healthy model), or nominal p < 0.01 and |log2FC| >= 0.5 in a cell type, then kept if padj<0.05 or found in >=2 cell types (same direction) or in a functional category. Category by known gene function (regex/name lists, hand-fixed some mismatches). `holds_healthy` = same direction and p<0.05 in the healthy model. Continuous age: Spearman of log2 donor CPM vs age p<0.05, same direction. `single_donor_driven` = group difference changes sign when any one donor is left out. `robust` = in >=2 cell types, holds in healthy, continuous-age supported, not Y/X-linked, not single-donor, best padj < 0.25, and (checked) the sign survives dropping any one disease group.

##### Markers (`age_markers.csv`; robust count in brackets)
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

##### Re-runs / checks
- Labelling re-run twice: first score ranked cardiomyocyte ambient genes as top in many bubbles and gave wrong labels (e.g. big pericyte/cardiomyocyte mix-ups); replaced by the expression rule above. A bug (adipocyte score NaN when its genes are missing from a sample's gene list) was fixed by requiring >=2 markers.
- Figures: fig3 uses the fixed palette, so brain types other than endothelial show as "other"; a full-type plot is `composition_brain_all_types.png`. The top-gene plots show some top genes driven by 2-3 donors (e.g. cardiomyocyte ASB9, PRUNE2); many top brain genes are lncRNA (AC...) with large differences between young MS and old donors.

## 4. Gene regulatory networks (SCENIC)

_Hub TF regulon activity vs age._ Folder: `analysis_results/grn_20261211_011432`

![fig6_regulon_heatmap](figures/grn_fig6_regulon_heatmap.png)

### Decision log (`grn_decision_log.md`)

#### GRN (SCENIC) decision log, brain + heart (run 20261211_004759)

**Inputs.** de_markers folder `analysis_results/de_markers_20261211_005715` (log read: markers are exploratory, almost none pass FDR). Cell-type-specific markers from `age_markers_per_celltype.csv` (up/down per cell type). Age groups from `analysis_results/bubbletree_20261211_005533/age_groups.csv`. Tissues analysed separately; healthy = `normal` (heart) / `healthy` (brain).

**Cell types run (11).** Brain: astrocytes, neurons, oligodendrocytes, OPC. Heart: cardiomyocytes, endocardial, endothelial, fibroblasts, macrophages, pericytes, smooth muscle. All have >=2 donors with >=20 cells in both age groups and 88-185 markers.
**Skipped:** brain phagocytes (9 markers, only 2 old donors), brain endothelial (no old donors); heart lymphatic (2 young donors), mast cells, t cells (7 markers), heart neurons (small, <=40 markers, 467 cells), NK/adipocytes (no markers, <2 young donors). Mast, T, lymphatic and heart neurons were skipped for few markers/cells and time, not because they failed.

**Matrices.** Log-normalized X, donors with >=20 cells of the type, random cap per donor (seed 0) = min(max(200, lower quartile of donor counts), 400). The 400 ceiling is only for run time. Genes: symbols, ENSG-only symbols dropped, shared symbols summed (in expm1 space, back to log1p). Genes missing from one donor's file are set to 0. Keep genes in >=10% of cells, plus all age markers, plus TFs in >=5% of cells.

| tag | cells | genes | TFs | markers in matrix | cap | max cells/donor | min cells/donor | largest/smallest donor | regulons (all) | run time s |
|---|---|---|---|---|---|---|---|---|---|---|
| brain_astrocytes | 1817 | 3607 | 529 | 176 | 275 | 275 | 213 | 1.3 | 153 | 260 |
| brain_neurons | 2800 | 7711 | 863 | 185 | 400 | 400 | 400 | 1.0 | 211 | 457 |
| brain_oligodendrocytes | 2544 | 1959 | 304 | 88 | 400 | 400 | 144 | 2.8 | 80 | 200 |
| brain_oligodendrocyte_progenitor_cells | 1085 | 3722 | 530 | 131 | 200 | 200 | 90 | 2.2 | 142 | 249 |
| heart_cardiomyocytes | 4888 | 5720 | 819 | 83 | 400 | 400 | 195 | 2.1 | 212 | 459 |
| heart_endocardial_cells | 2385 | 4666 | 746 | 46 | 200 | 200 | 57 | 3.5 | 196 | 323 |
| heart_endothelial_cells | 4832 | 3399 | 581 | 113 | 400 | 400 | 208 | 1.9 | 167 | 300 |
| heart_fibroblasts | 5200 | 4342 | 700 | 109 | 400 | 400 | 400 | 1.0 | 190 | 367 |
| heart_macrophages | 5059 | 4111 | 634 | 103 | 400 | 400 | 259 | 1.5 | 185 | 345 |
| heart_pericytes | 2550 | 2948 | 526 | 88 | 213 | 213 | 108 | 2.0 | 153 | 256 |
| heart_smooth_muscle_cells | 872 | 3505 | 601 | 143 | 200 | 200 | 62 | 3.2 | 174 | 258 |

(`regulons (all)` is the count from run_scenic.py; the tests use regulons with >=10 targets: 1513 in total.)

**Seeds / filters.** GRNBoost2 + AUCell seed 0, 16 workers, both ranking DBs. Donor mean AUCell over the capped cells. Welch t-test + Mann-Whitney (young vs old), Spearman with age, all donors and healthy only; BH within each cell type. Brain healthy-only has 1 young donor, so no t-test (NaN) and Spearman uses 4 donors (34, 61, 64, 68). Overlap: one-sided Fisher, regulon targets vs up+down markers present in the matrix, universe = matrix genes, BH per cell type.
**Hub rule (mine):** (>=3 markers and p_overlap<0.05) OR (>=5 markers and top 5 by marker count in the cell type) OR (activity changes with age, >=3 markers, regulon in the top quartile by size). Extra hub_tfs columns `loo_*` = Spearman sign / min |rho| after dropping each donor.

**Stability.** heart_fibroblasts re-run with GRNBoost2 seed 1 (same cells, name `heart_fibroblasts_seed1`): 122 of 158 regulons (seed 0, >=10 targets) also found with seed 1 (153 in seed 1). Median target Jaccard of shared regulons 0.27: TF identity fairly stable, exact target lists are not. Not checked for other cell types. Seed-1 files are not used in the tests.

**Re-runs / checks.** No SCENIC re-runs apart from the seed check. No regulon passes BH<0.05 for overlap, so hubs are nominal; no regulon activity test passes BH<0.1 either. Known TFs found: ERG/SOX17/FLI1 (endothelial), ERG/NFATC1 (endocardial), SPI1/IRF8/MAF (macrophages), MEF2A/HAND2/NKX2-5 (cardiomyocytes), NR2F2 (pericytes), NFIA/NFIB (astrocytes), SATB2 (neurons). Not found: TCF21 (fibroblasts; edges but no motif-supported regulon), OLIG2/SOX10 (not in the processed gene lists at all, so absent from brain oligodendrocyte and OPC matrices), MYOCD/SRF (SMC).
Plot `output/grn_top_regulons_by_age.png` viewed: brain astrocyte JUN/ATF4 decline relies on one young healthy donor (3458); brain young group is mostly MS (age and disease mixed). Heart SMC increases (THRB, KLF3, SOX6) look consistent but rest on 8 donors.

## 5. Pseudotime (Palantir)

_Donor mean pseudotime vs age (descriptive)._ Folder: `analysis_results/pseudotime_20261211_022355`

![fig7_pseudotime_by_age_heart](figures/pseudotime_fig7_pseudotime_by_age_heart.png)

### Decision log (`pseudotime_decision_log.md`)

#### Pseudotime decision log (run 20261211_004759; folder pseudotime_20261211_022355)

**Inputs.** GRN folder `analysis_results/grn_20261211_011432` (has hub_tfs.csv; log read). de_markers folder `analysis_results/de_markers_20261211_005715`: the same one the GRN log names (markers are exploratory, almost none pass FDR). Age groups from `analysis_results/bubbletree_20261211_005533/age_groups.csv`: the GRN split, heart young < 53 <= old (brain young < 50 <= old). Tissues are analysed separately; each tissue has one chemistry and one study (heart 10x 5' v1, brain 10x 3' v2); no batch correction was done.
**Excluded donors.** Heart `Sample_1941` (age 9, DCM): a child, 18 years younger than the next donor (27), would sit alone at the young end. Brain: none (34-68 y). Written to `excluded_samples.txt`.
**Root.** Heart `Sample_1939`: age 27, diabetes (not healthy). Healthy donors: heart young 1945 (39), 1950 (40), 1940 (44); old 1931 (68), 1946 (71), 1943 (75). Brain healthy: young 3458 only; old 3460, 3455, 3450.
**Brain skipped entirely.** The rule needs >=2 healthy donors per age group, and brain has only 1 healthy young donor (3458), so no brain cell type passed (also see `pseudotime_groups.csv`). No brain Palantir run, so no brain rows in any table and no brain fig7.
**Heart run (7).** GRN tag -> `obs['cell_type']`: heart_cardiomyocytes -> cardiomyocytes; heart_endocardial_cells -> endocardial cells; heart_endothelial_cells -> endothelial cells; heart_fibroblasts -> fibroblasts; heart_macrophages -> macrophages; heart_pericytes -> pericytes; heart_smooth_muscle_cells -> smooth muscle cells. All have 8-12 donors (>=20 cells), 3 healthy young + 3 healthy old, and root-donor cells. Skipped: heart neurons, lymphatic, mast, T, NK, adipocytes (not GRN cell types; several also fail the donor rule). `unknown` cells and cells in bubbles flagged in `celltype_labels.csv` removed (the processed files have no `cell_type_flag` column, so flags were joined by sample + leiden bubble).
**Pooling.** Per-donor cap = GRN rule min(max(200, lower quartile of donor counts), 400), seed 0 (`default_rng(0).choice`); it reproduces the GRN sampled cells exactly (all pooled cells found in the AUCell files). Caps 400/200/400/400/400/213/200 (card/endoc/endoth/fibro/macro/peri/SMC). Pericytes were first run with cap 203 (the quartile after dropping donor 1941), then re-run with the GRN cap 213 so all cells match AUCell. Cells x genes: 4488, 2185, 4432, 4800, 4659, 2337, 872 cells; 13,981 shared genes pooled; largest/smallest donor 2.1, 3.5, 1.9, 1.0, 1.5, 2.0, 3.2. X not re-normalized.
**Space.** XIST, TSIX and chrY genes removed (2 genes in the shared set). 2000 HVGs (seurat flavor, pooled, no donor batch). PCA on scaled HVGs (50 PCs computed), kept PCs above 1.25x the tail variance (PCs 41-50), range 10-30: 21, 18, 20, 19, 23, 14, 11 PCs. Neighbors k=30, UMAP seed 0. Age markers in the HVG set (not added on purpose): 39/88, 28/47, 59/118, 58/114, 39/112, 54/91, 91/152 (card/endoc/endoth/fibro/macro/peri/SMC), i.e. many markers are donor-variable genes.
**Donor separation (median share of 30 nearest neighbours from the same donor; chance ~0.09, SMC 0.14):** cardiomyocytes 0.93 (almost pure donor clusters), fibroblasts 0.62, endocardial 0.59, macrophages 0.55, SMC 0.45, endothelial 0.41, pericytes 0.41. Pseudotime therefore mostly orders donors; read it as a donor-level ordering.
**Palantir.** Seed 0, `--root-sample Sample_1939`, runner unchanged. Root = cell nearest the donor-1939 centroid in multiscale space (one per cell type). 10 diffusion components computed; multiscale components used: 6, 4, 4, 6, 2, 2, 3. 4 alternative roots from the same donor each. Raw Palantir/DPT stored as `pseudotime_age` / `dpt_pseudotime_age`. **No reversal or reorientation was applied.** Root stability: all alternative roots rho 1.00 except cardiomyocytes (min 0.56) and SMC (min -0.07, unstable). Palantir vs DPT rho: 0.90, 0.79, 0.18, 0.76, -0.39, 0.07, 0.87. |rho| with total_counts <= 0.22 and with pct_mt <= 0.24 (no strong technical axis).
**Gene / regulon tests.** Per-donor Spearman (cells of that donor), summarised over donors; "consistent" = sign same in >=75% of donors; "strong" = consistent, sign-test p<0.05 and |median rho|>=0.1. Regulons: >=10 targets; AUCell cells matched to pooled cells = all cells for all 7 types (per donor in `pseudotime_regulon_cells_matched.csv`). No MAGIC. `found_in_seed1` only for fibroblasts (others `not_tested`). Reprogramming (Yamanaka) data: none in this data set, none used.
**Re-runs.** Pericytes re-run once (cap 203 -> 213, above). A first version of the gene summary had an index-alignment bug (no gene "consistent"); fixed and re-run. Nothing else tuned.

## 6. In silico TF perturbation (CellOracle)

_Hub TFs vs random TFs._ Folder: `analysis_results/perturbation_20261211_023734`

![fig8_null_heart_cardiomyocytes](figures/perturbation_fig8_null_heart_cardiomyocytes.png)

![fig8_null_heart_endothelial_cells](figures/perturbation_fig8_null_heart_endothelial_cells.png)

![fig8_null_heart_fibroblasts](figures/perturbation_fig8_null_heart_fibroblasts.png)

![fig8_null_heart_macrophages](figures/perturbation_fig8_null_heart_macrophages.png)

![fig8_null_heart_pericytes](figures/perturbation_fig8_null_heart_pericytes.png)

![fig8_null_heart_smooth_muscle_cells](figures/perturbation_fig8_null_heart_smooth_muscle_cells.png)

### Decision log (`perturbation_decision_log.md`)

#### Perturbation (CellOracle) decision log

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

## 7. In silico TF perturbation (scGPT foundation model)

_The same hub TFs scored with scGPT, against CellOracle (optional stage)._ Folder: `analysis_results/scgpt_20261211_145134`

![fig8b_scgpt_vs_celloracle](figures/scgpt_fig8b_scgpt_vs_celloracle.png)

### Decision log (`scgpt_decision_log.md`)

#### scGPT perturbation decision log (script stage, no agent)

Zero-shot in silico perturbation with the pretrained scGPT whole-human model (`src/06_perturbation/run_scgpt.py`): the same hub TFs, pre-specified modes and random-TF null as CellOracle, scored in scGPT's cell-embedding space instead of gene space.

##### Settings
- Model: `/app/data/scgpt/whole_human`; tokens per cell 1200 (top expressed genes, no random sampling); binning ties sent to the middle bin (deterministic).
- Cells per donor (max): 100; random null TFs requested: 100; seed 0.
- Score: cosine between the mean embedding shift of old cells (donor means first) and young - old, on all donors and on healthy donors; empirical p against the random TFs in the same mode.

##### Cell types
| cell type | device | donors (young/old) | cells | hubs simulated | null TFs | seconds | note |
|---|---|---|---|---|---|---|---|
| heart cardiomyocytes | cuda (NVIDIA GeForce RTX 5090) | 4/8 | 1200.0 | 2.0 of 2 | 100.0 | 258.0 |  |
| heart endocardial cells | cuda (NVIDIA GeForce RTX 5090) | - | nan | nan of 0 | nan | nan |  |
| heart fibroblasts | cuda (NVIDIA GeForce RTX 5090) | 4/8 | 1200.0 | 7.0 of 7 | 100.0 | 244.0 |  |
| heart smooth muscle cells | cuda (NVIDIA GeForce RTX 5090) | 4/4 | 710.0 | 17.0 of 17 | 100.0 | 154.0 |  |

**Failed cell types** (see `scgpt_<tag>.log`): heart_endothelial_cells, heart_macrophages, heart_pericytes

##### Results (exploratory)
- 26 hub pairs scored; all-donor p<0.05: 3; p<0.10 in both scorings: 6; BH q<0.05 across all hubs: 0.
- Compared with CellOracle (`/app/analysis_results/perturbation_20261211_023734`): 25 hubs scored by both; Spearman rho of null percentiles 0.23; same cosine sign 16/25; p<0.10 in both scorings in both models: 2.

| cell type | TF | mode | scGPT p all / healthy | CellOracle p all / healthy |
|---|---|---|---|---|
| heart smooth muscle cells | KLF7 | knockout | 0.010 / 0.010 | 0.010 / 0.010 |
| heart smooth muscle cells | THRB | knockout | 0.050 / 0.030 | 0.020 / 0.020 |
| heart smooth muscle cells | NFIC | knockout | 0.010 / 0.051 | 0.257 / 0.287 |
| heart smooth muscle cells | NFIA | knockout | 0.059 / 0.071 | 0.129 / 0.129 |
| heart smooth muscle cells | FOXO1 | knockout | 0.069 / 0.071 | 0.436 / 0.515 |
| heart smooth muscle cells | SOX6 | knockout | 0.079 / 0.051 | 0.485 / 0.446 |
| heart smooth muscle cells | MAFK | knockout | 0.267 / 0.374 | 0.020 / 0.020 |
| heart smooth muscle cells | KLF12 | knockout | 0.465 / 0.576 | 0.020 / 0.020 |
| heart smooth muscle cells | KLF3 | knockout | 0.683 / 0.657 | 0.030 / 0.040 |

##### Limitations
- Zero-shot: scGPT was not fine-tuned on any perturbation data, and removing or raising one gene among ~1,200 input genes moves the embedding only a little. Benchmarks report that foundation models do not beat simple baselines at predicting perturbation effects, so this is a second, differently built model view, not stronger evidence.
- The score lives in embedding space, not gene space; it cannot say which genes would change.
- Knockout only changes cells whose input contains the TF (`frac_old_cells_with_tf`); null TFs are not matched on expression.
- Same donors, hubs and selection as CellOracle, so agreement between the two models is consistency under the same selection, not independent replication.

## 8. Candidate prioritization

_From hub TFs to bench candidates._ Folder: `analysis_results/validation_20261211_150608`

![fig9_funnel](figures/validation_fig9_funnel.png)

See [validation_plan.md](validation_plan.md).

### Decision log (`validation_decision_log.md`)

#### Validation (Step 5) decision log: PROPOSAL stage, nothing tested

**Perturbation run used:** `analysis_results/perturbation_20261211_023734` (has `perturbation_summary.csv`; decision log read first; folder not modified). Pipeline run 20261211_004759. Output: `analysis_results/validation_20261211_150608`.
**scGPT:** `analysis_results/scgpt_20261211_145134` (decision log read; passed via `--scgpt-dir`). scGPT scored 26 hubs (heart cardiomyocytes, fibroblasts, SMC; endothelial, macrophages, pericytes failed). It agrees (both p<0.10) with 2 of 5 shortlisted candidates (KLF7, THRB). It does not change the shortlist. Agreement is consistency, not replication (same hubs, donors, selection).

**Thresholds (script defaults, unchanged):** alpha 0.05, near-miss 0.10. Shortlist = empirical p below the threshold in both all-donor and healthy-only scoring (beats_null_both or near_miss). passes_bh = BH q<0.05 in both.
**Counts:** 65 hub pairs (brain and heart) -> 41 simulated (heart only; brain not simulated, 3 hubs absent from the base GRN, others skipped) -> 8 with all-donor p<0.05 -> **5 shortlisted** (all beat the null in both scorings, 0 near-misses) -> **0 pass BH** (best q 0.138 all-donor, 0.203 healthy). Shortlist: heart smooth muscle cells KLF7, THRB, KLF12, MAFK, KLF3 (all knockout / loss_of_function).
**Figure:** the bar funnel `fig9_funnel.png` (65 hub pairs > 32, so the dot grid was not used). Viewed.

**DGIdb:** endpoint https://dgidb.org/api/graphql. This run made no new requests: all five genes were already in `analysis_results/validation_cache/dgidb_cache.json` (cached earlier, query dates below, none today's re-query). No query failure occurred. Per gene:
- KLF7: found_in_dgidb=False, interactions=0, approved drugs=0, queried_at 2026-12-11T07:11:39+0000
- THRB: found_in_dgidb=True, interactions=109, approved drugs=28, queried_at 2026-12-10T03:03:39+0000
- KLF12: found_in_dgidb=True, interactions=2, approved drugs=2, queried_at 2026-12-10T03:03:39+0000
- MAFK: found_in_dgidb=True, interactions=1, approved drugs=1, queried_at 2026-12-11T07:11:39+0000
- KLF3: found_in_dgidb=False, interactions=0, approved drugs=0, queried_at 2026-12-10T00:24:00+0000
Zeros (KLF7, KLF3) mean "not found in DGIdb / no records", the expected answer for TFs, not evidence of undruggability. THRB's 28 approved drugs are almost all agonists, which do not match a predicted knockout; no approved inhibitory record exists. KLF12 (gimeracil, sorafenib) and MAFK (rifampin) records have no stated direction and are probably not selective inhibitors.

**Stress-gene flag:** none of the 5 shortlisted TFs is flagged. Flagged hubs (8, none shortlisted):
- heart pericytes FOSL2: p all/healthy 0.212/0.222, rank 7, not shortlisted
- heart smooth muscle cells JUNB: p all/healthy 0.129/0.248, rank 8, not shortlisted
- heart pericytes FOS: p all/healthy 0.040/0.394, rank 14, not shortlisted
- heart pericytes NFIL3: p all/healthy 0.424/0.535, rank 23, not shortlisted
- heart pericytes JUNB: p all/healthy 0.758/0.434, rank 27, not shortlisted
- heart smooth muscle cells ATF3: p all/healthy 0.733/0.762, rank 29, not shortlisted
- heart fibroblasts FOS: p all/healthy 0.010/0.881, rank 34, not shortlisted
- heart fibroblasts EGR1: p all/healthy 0.257/0.970, rank 40, not shortlisted
FOS in fibroblasts (p 0.010 all donors) and pericytes (p 0.040) look like hits in the all-donor score only; both fail the healthy-only score, and FOS is an immediate-early dissociation-stress gene, so an age signal there may be a handling artifact. They were left out by the rule, not dropped silently. Note KLF3/7/12 are not in the flagged list (only KLF2/4/6); whether they respond to handling is not checked.

**Limitations carried over:** only heart (12 donors after excluding Sample_1941; 4 young / 8 old, 3+3 healthy; SMC-specific counts may be smaller, scGPT used 4/4 in SMC); weak age signals; nominal hubs (no regulon BH-significant at the GRN stage); hubs selected on age-associated activity so beating random TFs is partly selection; null TFs not matched on expression/out-degree; healthy-only score uses the network fitted on all donors; generic hg19 promoter base GRN, linear model, no feedback or protein effects; KO/OE are mirror images; SMC pseudotime root is unstable; no result survives BH. scGPT is zero-shot, embedding space, and may not beat simple baselines. All outputs are computational hypotheses, not evidence of rejuvenation.
**Plan caveats:** clocks (Horvath/PhenoAge/GrimAge, transcriptomic clocks) could not be confirmed as validated in cultured vascular SMC. Delivery and feasibility statements are my own reasoning. The predicted gene-effects file holds the old-cell shift, not a young-minus-old column.
**Outputs:** candidate_table.csv, candidate_genes.txt, dgidb_summary.csv, dgidb_interactions.csv, dgidb_gene_categories.csv, fig9_funnel.png, validation_plan.md, this log.
