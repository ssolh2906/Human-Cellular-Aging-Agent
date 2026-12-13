# Human cellular aging: pipeline report

Run `20261211_071309`, built 2026-12-11 18:04. Every result here is exploratory: few donors, age overlaps with disease, and see each stage's log for what passed multiple-testing correction.

| Stage | Results folder | Source |
|---|---|---|
| qc | `analysis_results/qc_20261211_071323` | run |
| bubbletree | `analysis_results/bubbletree_20261211_071828` | run |
| de_markers | `analysis_results/de_markers_20261211_071939` | run |
| grn | `analysis_results/grn_20261211_072447` | run |
| pseudotime | `analysis_results/pseudotime_20261211_081732` | run |
| perturbation | `analysis_results/perturbation_20261211_082549` | run |
| scgpt | `analysis_results/scgpt_20261211_175420` | run |
| validation | `analysis_results/validation_20261211_180319` | run |

## 1. QC and normalization

_Cells kept per sample._ Folder: `analysis_results/qc_20261211_071323`

![fig2_qc_cells](figures/qc_fig2_qc_cells.png)

### Decision log (`qc_decision_log.md`)

#### QC decision log (brain, 10x 3' v2)

| sample | age | tissue | format | cells before | cells after | doublets removed | genes kept | QC thresholds | PCs | status |
|---|---|---|---|---|---|---|---|---|---|---|
| Sample_3443 | 35 | brain | 10x 3' v2 | 24241 | 4948 | 3 | 22194 | genes≥400, mito<10%, gene in ≥3 cells | 12 (k=15) | ok |
| Sample_3444 | 50 | brain | 10x 3' v2 | 6618 | 2093 | 14 | 21559 | genes≥350, mito<10%, gene in ≥3 cells | 15 (k=15) | ok |
| Sample_3447 | 34 | brain | 10x 3' v2 | 80129 | 6877 | 1 | 23530 | genes≥400, mito<10%, gene in ≥3 cells | 12 (k=20) | ok |
| Sample_3450 | 68 | brain | 10x 3' v2 | 74513 | 3838 | 78 | 23939 | genes≥300, mito<10%, gene in ≥3 cells | 15 (k=15) | ok |
| Sample_3455 | 64 | brain | 10x 3' v2 | 35988 | 4711 | 99 | 22764 | genes≥400, mito<10%, gene in ≥3 cells | 15 (k=15) | ok |
| Sample_3458 | 34 | brain | 10x 3' v2 | 24185 | 3014 | 17 | 23818 | genes≥400, mito<10%, gene in ≥3 cells | 12 (k=15) | ok |
| Sample_3460 | 61 | brain | 10x 3' v2 | 47755 | 3963 | 1 | 20740 | genes≥300, mito<10%, gene in ≥3 cells | 15 (k=15) | ok |

All inputs were raw integer counts (unfiltered, with many empty/ambient droplets of ~60-150 genes), so cell filtering was needed. No sample was pre-normalized.
Common steps: min genes per cell chosen at the valley between the ambient peak and the real-nuclei bump (per sample, plot output/qc_cutoffs_brain.png); mito <10% (brain nuclei, low mito); ribo/hb computed but not filtered. Scrublet (random_state=0) after cell filter on raw counts, predicted doublets removed. counts -> layers['counts'], normalize 1e4 + log1p; 2000 HVG (seurat flavor), PCA(50, HVG mask, X untouched), neighbors, UMAP (random_state=0). PCs chosen from elbow (output/qc_elbow_brain.png).

##### Skipped steps
None skipped.

##### Re-runs
Fixed a scanpy API name (`sc.pp.calculate_qc_metrics`) after first call failed. A GMM-based automatic threshold was tried and rejected (poor fit); thresholds set by eye from histograms. Heart samples are out of scope and untouched.

##### Notes
Doublet rates are low (0.01-2.1%; scores unimodal with a short tail), plausible for the ~3-7k nuclei kept, but Scrublet's auto threshold may under-call.

## 2. Clustering and young/old grouping

_Donors by age and disease, with the young/old split._ Folder: `analysis_results/bubbletree_20261211_071828`

![fig1_donors_brain](figures/bubbletree_fig1_donors_brain.png)

### Decision log (`bubbletree_decision_log.md`)

#### Bubbletree decision log (brain)

QC folder used: `analysis_results/qc_20261211_071323` (all 7 brain samples ok). Tree folder: `/app/analysis/bubbletree_20261211_071839`.

##### Age grouping
Brain only. Cut at 50: young <50 (34, 34, 35), old ≥50 (50, 61, 64, 68). The 35→50 gap is the largest in the donor ages. Caveat: 50 is the youngest 'old' donor, only 15 y above the young group, and groups are small (3 vs 4). Disease overlaps with age: young = 2 MS + 1 healthy; old = 1 MS (age 50) + 3 healthy, so age and MS are partly confounded.

##### Samples
| sample | age | tissue | disease | age group | resolution | bubbles | largest bubble | status |
|---|---|---|---|---|---|---|---|---|
| Sample_3443 | 35 | brain | multiple sclerosis | young | 0.5 | 9 | 34% | ok |
| Sample_3444 | 50 | brain | multiple sclerosis | old | 0.5 | 11 | 36% | ok |
| Sample_3447 | 34 | brain | multiple sclerosis | young | 0.5 | 11 | 38% | ok |
| Sample_3450 | 68 | brain | healthy | old | 0.5 | 13 | 32% | ok |
| Sample_3455 | 64 | brain | healthy | old | 0.5 | 14 | 33% | ok |
| Sample_3458 | 34 | brain | healthy | young | 0.5 | 11 | 21% | ok |
| Sample_3460 | 61 | brain | healthy | old | 0.8 | 14 | 19% | ok |

##### Re-runs
Tried Leiden resolutions 0.3/0.5/0.8 on all samples before building. Used 0.5 (9–14 bubbles); 3460 uses 0.8 because at 0.5 one bubble held 47% of cells (now 19%). No failed samples. Trees checked visually for 3447 and 3460 only (others only by bubble counts/sizes).

## 3. Cell types and young vs old DE

_Cell type composition, volcano plots, top genes per donor._ Folder: `analysis_results/de_markers_20261211_071939`

![fig3_celltype_composition_brain](figures/de_markers_fig3_celltype_composition_brain.png)

![fig4_volcano_brain_astrocytes](figures/de_markers_fig4_volcano_brain_astrocytes.png)

![fig4_volcano_brain_neurons](figures/de_markers_fig4_volcano_brain_neurons.png)

![fig4_volcano_brain_oligodendrocyte_progenitor_cells](figures/de_markers_fig4_volcano_brain_oligodendrocyte_progenitor_cells.png)

![fig4_volcano_brain_oligodendrocytes](figures/de_markers_fig4_volcano_brain_oligodendrocytes.png)

![fig4_volcano_brain_phagocytes](figures/de_markers_fig4_volcano_brain_phagocytes.png)

![fig5_genes_brain_astrocytes](figures/de_markers_fig5_genes_brain_astrocytes.png)

![fig5_genes_brain_neurons](figures/de_markers_fig5_genes_brain_neurons.png)

![fig5_genes_brain_oligodendrocyte_progenitor_cells](figures/de_markers_fig5_genes_brain_oligodendrocyte_progenitor_cells.png)

![fig5_genes_brain_oligodendrocytes](figures/de_markers_fig5_genes_brain_oligodendrocytes.png)

![fig5_genes_brain_phagocytes](figures/de_markers_fig5_genes_brain_phagocytes.png)

### Decision log (`de_markers_decision_log.md`)

#### DE markers decision log (brain)

Trees: `/app/analysis/bubbletree_20261211_071839` (the folder named in the bubbletree log; `bt.latest_run_dir()` gave the same). QC/bubbletree results folders: qc_20261211_071323, bubbletree_20261211_071828. 7 brain samples, all trees and processed files present.

##### Labeling
Bubble = Leiden cluster. Each bubble scored by mean z-scored log expression of marker sets (astrocytes, oligodendrocytes, OPC, neurons, phagocytes/microglia, endothelial, stromal, T, B), checked by hand on ambiguous bubbles, and two trees viewed. Cell types are written to `obs['cell_type']` in the processed files. 83 bubbles: 42 neurons, 13 oligodendrocytes, 7 OPC, 7 astrocytes, 6 phagocytes, 1 endothelial, **7 unknown** (mixed glia / neuron+glia / mixed vascular). 16 bubbles flagged (7 unknown, plus low counts, high mt, or ambient oligodendrocyte RNA; see `flag` column).
Caveats: AQP4, SNAP25, P2RY12, OLIG2, CD3D, CD79B were absent from the processed data, so markers are weaker. Oligodendrocytes are labelled "oligodendrocytes" (the metadata only lists "gila cells"). Excitatory and inhibitory neurons are merged as "neurons". No real T or B cells found (the lymphoid scores came from vascular bubbles). Stromal cells: no clean bubble. Phagocytes show ambient PLP1.

##### Comparisons
Pseudobulk = summed raw counts per sample x cell type. No sample x cell type had <20 cells (0 dropped); unknown bubbles excluded.
| cell type | young | old | status |
|---|---|---|---|
| astrocytes, neurons, OPC, oligodendrocytes | 3 | 4 | tested |
| phagocytes | 2 | 4 | tested (3458 has no phagocyte bubble; both young are MS) |
| endothelial cells | 1 | 0 | skipped (<2 donors per group) |
Healthy donors: young = 1 (3458), old = 3 (3460, 3455, 3450). Young = 2 MS + 1 healthy; old = 1 MS + 3 healthy. **Healthy-only PyDESeq2 models were NOT run**: only 1 healthy young donor, below the 2-per-group rule. So no `_healthy.csv` files exist. Instead I report a descriptive check: does the old-vs-young direction in healthy donors (3 vs 1) match (`holds_healthy_donors_direction`). This is weak.

##### Method
PyDESeq2 `~age_group`, contrast old vs young, genes with <10 total counts dropped, no failures. Marker list = nominal p<0.05 and |log2FC|>=0.5 and baseMean>=10, kept if padj<0.1 in one cell type, or found in >=2 cell types in the same direction, or in a known function group. Also per gene: Spearman vs continuous age, leave-one-donor-out direction, healthy-direction. `robust_shared` = >=2 cell types, continuous age and leave-one-out agree, healthy direction agrees in >=2 types, no confound caveat (149 genes: 125 down, 24 up). Very few genes pass padj<0.05 (3-5 per cell type), so most hits are nominal only (`padj_tier`).
Category was assigned by gene-name rules from known function (not by direction); unmatched genes = `other`.

##### Marker counts (age_markers.csv)
| direction | category | n | examples |
|---|---|---|---|
| down | inflammation/SASP | 14 | HLA-DPA3, HLA-C, CD74, B2M |
| down | metabolism/OXPHOS | 47 | SCD, PKM, ENO2, MT-ND2, ATP5F1B |
| down | proteostasis | 21 | DNAJC6, LAMP2, DNAJA1, UCHL1 |
| down | stress/dysfunction | 9 | ATF4, CLU, GPX4, APOE |
| down | other | 131 | APLP1, CCK, TUBA1A |
| up | inflammation/SASP | 7 | F13A1 (phagocytes, padj 0.003), TNFAIP6, IL6R |
| up | metabolism/OXPHOS | 2 | LPL, CPT1A |
| up | proteostasis | 7 | USP54, CTSZ, PDIA3 |
| up | stress/dysfunction | 1 | NQO1 |
| up | other | 39 | PDZD2, KCNAB1, ARL17B* |
No senescence genes (CDKN1A, CDKN2A, IL6, CXCL8) passed. HLA/B2M go DOWN with age, opposite to the usual expectation; young donors include 2 MS donors, so this may be an MS effect, not age.
*Confounds: the strongest padj hits (ARL17B, KANSL1, AC103810.1, AC126544.1) sit at the 17q21.31 inversion locus and are perfectly split by age group (possible genotype); Y-linked genes (UTY, USP9Y, PCDH11Y...) are up only because young donors are all female and old are 2/4 male. These are kept in the list with a `caveat` and excluded from `robust_shared` and from the figure genes.

##### Re-runs
Labels were revised once after checking markers by hand (lymphoid scores moved to vascular/neuron bubbles; mixed glia -> unknown). The category rules were tightened once (ribosomal/translation genes moved to `other`). Fig 3 uses a heart-only colour palette, so most brain types show as "other" (style not changed). Figure genes were top-6 by p-value without caveat genes; PLP1 in phagocytes is ambient RNA.

## 4. Gene regulatory networks (SCENIC)

_Hub TF regulon activity vs age._ Folder: `analysis_results/grn_20261211_072447`

![fig6_regulon_heatmap](figures/grn_fig6_regulon_heatmap.png)

### Decision log (`grn_decision_log.md`)

#### GRN (pySCENIC) decision log, brain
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

## 5. Pseudotime (Palantir)

_Donor mean pseudotime vs age (descriptive)._ Folder: `analysis_results/pseudotime_20261211_081732`

![fig7_pseudotime_by_age_brain](figures/pseudotime_fig7_pseudotime_by_age_brain.png)

### Decision log (`pseudotime_decision_log.md`)

#### Pseudotime decision log (brain)
- de_markers: `analysis_results/de_markers_20261211_071939` = the folder GRN used (same). Read its log: no gene passes FDR meaningfully, markers are exploratory. grn: `analysis_results/grn_20261211_072447` (has hub_tfs.csv). bubbletree: `analysis_results/bubbletree_20261211_071828`.
- Young/old split = GRN's: young <50 (3443 35y MS, 3447 34y MS, 3458 34y healthy), old >=50 (3444 50y MS, 3450 68y, 3455 64y, 3460 61y healthy). Healthy donors: young = 3458 only; old = 3450, 3455, 3460.
- Excluded donors: none (all adults 34-68, no outlier). `excluded_samples.txt` is empty.
- Root: Sample_3458 (34 y, healthy). Tied in age with 3447 (34 y, MS); I picked the healthy one. Root cell = donor-medoid in multiscale space (cells in `palantir_*.log`); 4 alternative roots from the same donor.
- One batch: all 7 donors are the same study and chemistry (10x 3' v2). No batch correction applied. Tissue = brain only. No reprogramming (Yamanaka) samples exist; none sought.
- GRN tag -> obs['cell_type']: brain_astrocytes->astrocytes, brain_neurons->neurons, brain_oligodendrocyte_progenitor_cells->oligodendrocyte progenitor cells, brain_oligodendrocytes->oligodendrocytes (phagocytes tag not run).
- Cells excluded: `unknown` and cells in bubbles flagged in de_markers `celltype_labels.csv` (flags are not in the processed obs, so I mapped sample+leiden to bubble). The GRN run did not drop flagged cells, so AUCell overlap is partial (see `aucell_match_per_donor.csv`). Flagging removed all astrocytes of 3447 and all oligodendrocytes of 3460.
- DEVIATION: the rule "at least 2 healthy donors per age group" cannot be met by any group (only 1 healthy young donor). I used >=2 donors per age group (all donors) and >=20 cells per donor, as the GRN/DE stages did. Healthy-only tests therefore use 1 young + 3 old donors (oligodendrocytes 1 + 2) and are very weak.
- Run: astrocytes 1512 cells (6 donors; young 3443, 3458; old 4), neurons 4200 (7), OPC 1263 (7), oligodendrocytes 2602 (6; young 3; old 3444, 3450, 3455). Skipped: phagocytes (no root-donor cells; no healthy young), endothelial, unknown.
- Per-donor cap, same as GRN, rng seed 0: astrocytes 270 (largest/smallest 1.25), neurons 600 (1.0), OPC 200 (2.2), oligodendrocytes 500 (4.9, donor 3458 has 102 cells). Each matrix: 2000 HVGs (seurat flavour on pooled log X, no donor batch key; 24-28 sex-linked genes removed first), 19k shared genes before HVG.
- Age markers in HVG set (not added on purpose): astrocytes 39/142, neurons 37/104, OPC 36/131, oligodendrocytes 54/125.
- New PCA on scaled HVGs: PCs = 10 (astrocytes, OPC, oligodendrocytes; variance explained 5%, 4%, 3%) and 15 (neurons, 12%), chosen by elbow rule (floor 10). Multiscale diffusion components: 5, 3, 5, 7 (of 10 computed). Palantir seed 0, 30 neighbours, 500 waypoints.
- Donor mixing (median share of 30 nearest neighbours from the same donor, expected if mixed ~0.14-0.19): astrocytes 0.72, neurons 0.38, OPC 0.48, oligodendrocytes 0.79. Cells cluster strongly by donor (root donor 3458 forms its own island in astrocytes), so every axis is largely a donor-level ordering. See `donor_separation.csv`.
- No post-hoc reversal. `pseudotime_age` / `dpt_pseudotime_age` are the raw root-defined values.
- Re-runs: none for Palantir; pooled inputs and runner run once each. The whole script was re-run once from scratch to confirm identical outputs.
- Checks that the age tests are descriptive: root was picked by age.

#### Summary
No cell type shows an axis that follows age; label "axis does not follow age" in all tables.
| cell type | rho all (exact p) | rho healthy (p) | LODO rho (all) | root stability min | Palantir vs DPT |
|---|---|---|---|---|---|
| astrocytes | 0.49 (0.36) | 0.40 (0.75) | 0.10 to 0.80 | 1.00 | 0.90 |
| neurons | -0.50 (0.25) | -0.20 (0.92) | -0.77 to -0.31 | 0.22 (1 of 4 roots) | 0.57 |
| OPC | 0.05 (0.92) | 1.00 (0.08) | -0.37 to 0.43 | 1.00 | 0.83 |
| oligodendrocytes | 0.23 (0.65) | 1.00 (0.33) | -0.36 to 0.50 | 0.33 (1 of 4 roots) | 0.62 |
- Mostly the axis separates the root donor 3458 (low) from all others (near equal). OPC and oligodendrocyte healthy rho = 1.0 is 4 (3) donors with the root as the lowest and tiny differences among old donors; with one young healthy donor it is not evidence of aging. Mann-Whitney young vs old is never significant (smallest exact p 0.23 all, 0.5 healthy).
- Neurons: axis runs towards a small group of cells with inhibitory-neuron genes (ERBB4, GAD1/GAD2, SLC6A1, rho 0.5-0.6 in all 7 donors) and falls for SATB2 (excitatory) regulon, so it is a neuron-subtype axis (merged excitatory/inhibitory), not age. Root stability is low for neurons and oligodendrocytes (one alternative root), so those axes are not stable.
- Counts/mito correlations are weak to moderate (|rho| <=0.39; strongest pct_mt 0.39 in neurons), so a technical axis is not the main driver but cannot be excluded.
- Genes/regulons: per-donor sign-consistent genes are mostly weak (|median rho| ~0.1-0.2) except neurons. Age markers that rise/fall consistently and also match their age direction: astrocytes 10, neurons 6, OPC 10, oligodendrocytes 17 (of 29, 58, 29, 58 consistent markers); with a non-age axis this is chance-level (about a third to a half). Consistent regulons: neurons MAF, ZBTB20, BACH2, SOX6 up, SATB2 down; astrocytes SMAD9 up, TCF7L2/GLI3 down; OPC and oligodendrocytes TCF4 up (weak, rho 0.1-0.2).
- Hub TFs (10 tested, `pseudotime_hub_tfs.csv`): rho small. Neurons KLF9 (-0.29, 6/7 donors) and OPC FOS (-0.14, 6/7) fall along pseudotime, in line with the GRN direction; all others are near 0 or inconsistent. Direction agreement with GRN is not meaningful since the axis is not age. found_in_seed1: JUN (astrocytes) True; others not_tested. SKI (phagocytes) not run.
- Unsure: tie at youngest age (3447 vs 3458; different root would change results, especially for the root-donor island); small donor numbers (n=6-7, 1 healthy young); flagged-cell removal makes AUCell coverage partial; HVG selection includes many age markers; MS and age are confounded.

## 6. In silico TF perturbation (CellOracle)

_Hub TFs vs random TFs._ Folder: `analysis_results/perturbation_20261211_082549`

![fig8_null_brain_astrocytes](figures/perturbation_fig8_null_brain_astrocytes.png)

![fig8_null_brain_neurons](figures/perturbation_fig8_null_brain_neurons.png)

![fig8_null_brain_oligodendrocyte_progenitor_cells](figures/perturbation_fig8_null_brain_oligodendrocyte_progenitor_cells.png)

![fig8_null_brain_oligodendrocytes](figures/perturbation_fig8_null_brain_oligodendrocytes.png)

### Decision log (`perturbation_decision_log.md`)

#### Perturbation (CellOracle) decision log - brain
##### Inputs
- pseudotime: `analysis_results/pseudotime_20261211_081732` (log read; `excluded_samples.txt` empty, so no donors excluded)
- grn: `analysis_results/grn_20261211_072447` (log read; `hub_tfs.csv`, `regulons_<tag>.csv`)
- Tissue: brain only (7 donors). Age groups as recorded by pseudotime/GRN: young <50 (3443, 3447, 3458), old >=50 (3444, 3450, 3455, 3460). Not reassigned; pseudotime root (Sample_3458) not changed.
- Healthy-only scoring: 1 young healthy donor (3458) vs 3 old healthy (oligodendrocytes: 1 vs 2).
##### Method
- CellOracle 0.18.0 (`.venv-celloracle`), fixed `run_celloracle.py`, human promoter base GRN `hg19_gimmemotifsv5_fpr2`. Settings: gene set `hubs_targets` (HVGs + hub TFs + regulon targets), 100 null TFs requested, n_pcs 50, knn_k 30, bagging ridge (alpha 10, 20 bagging runs), 3 propagation steps, seed 0, 8 jobs. Rebuilt HVG counts matched the input (r = 1.0).
- Pre-specified mode: KO if up_with_age, OE if down_with_age. Each TF counted once.
##### Cell types
| cell type | cells | genes | donors young/old | hubs | simulated | skipped | null TFs |
|---|---|---|---|---|---|---|---|
| astrocytes | 1512 | 2056 | 2/4 | JUN | 1 | 0 | 65 |
| neurons | 4200 | 2219 | 3/4 | MEF2D, KLF9, GABPA | 3 | 0 | 69 |
| OPC | 1263 | 2374 | 3/4 | JUND, FOS, ATF2, NFIB | 4 | 0 | 79 |
| oligodendrocytes | 2602 | 2052 | 3/3 | FOS, ZBTB7A | 2 | 0 | 58 |
- Not run: phagocytes (SKI): pseudotime skipped it (no root-donor cells, no healthy young donor), so no h5ad. Endothelial and unknown: skipped upstream.
- No failures. All 4 runs exit code 0. No hub was skipped for missing expression, base GRN or old-model links.
- Fewer than 100 null TFs were available in every type (58-79), so the smallest possible p is ~0.013-0.017, not 0.01.
##### Results (exploratory; pre-specified mode; reversal cosine, null percentile all/healthy; within-type BH all/healthy)
- neurons: KLF9 OE 0.63 (98.6/98.6; 0.043/0.043), MEF2D OE 0.52 (98.6/98.6), GABPA OE 0.41 (97.1/97.1).
- OPC: ATF2 OE 0.14 (100/98.7; BH 0.025/0.05), FOS OE 0.11 (100/100), NFIB KO 0.06 (86/84), JUND OE 0.02 (89/43).
- oligodendrocytes: FOS OE 0.13 (100/100; BH 0.034), ZBTB7A OE -0.13 (12/3).
- astrocytes: JUN OE 0.11 (88/100; BH all 0.14, healthy 0.015).
- Best-of-both nulls are lower for several (e.g. OPC JUND 56, ATF2 healthy 66, FOS healthy 80; oligodendrocyte FOS 90; astrocyte JUN all 85), so those results depend on the mode choice.
- KO/OE effect correlation is -0.92 to -1.0 everywhere (mirror images, not independent).
##### Limitations
- 7 donors, 1 healthy young donor, no age effect survives FDR in earlier stages, and the pseudotime axis does not follow age. MS and age are mixed.
- Direction scores are cosine with the young-old signature that comes from the same donors; they are not significance tests. Empirical p is relative to random TFs in the same model only.
- Hubs were chosen for age-associated activity and their regulon targets are in the gene set, so beating random TFs partly reflects selection. Null TFs are not matched on expression or out-degree. Null pool is small.
- FOS/JUN/JUND/ATF2 are immediate-early genes driven by the single young healthy donor (GRN log); high scores there may reflect donor/stress signal.
- Base GRN is hg19 promoter-only, not brain-specific; linear model; no feedback or protein effects.
- These are computational hypotheses, not validated and not evidence of rejuvenation.

## 7. In silico TF perturbation (scGPT foundation model)

_The same hub TFs scored with scGPT, against CellOracle (optional stage)._ Folder: `analysis_results/scgpt_20261211_175420`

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
| brain astrocytes | cuda (NVIDIA GeForce RTX 5090) | 2/4 | 600 | 1 of 1 | 100 | 135 |  |
| brain neurons | cuda (NVIDIA GeForce RTX 5090) | 3/4 | 700 | 3 of 3 | 100 | 150 |  |
| brain oligodendrocyte progenitor cells | cuda (NVIDIA GeForce RTX 5090) | 3/4 | 689 | 4 of 4 | 100 | 141 |  |
| brain oligodendrocytes | cuda (NVIDIA GeForce RTX 5090) | 3/3 | 600 | 2 of 2 | 100 | 107 |  |

##### Results (exploratory)
- 10 hub pairs scored; all-donor p<0.05: 0; p<0.10 in both scorings: 1; BH q<0.05 across all hubs: 0.
- Compared with CellOracle (`/app/analysis_results/perturbation_20261211_082549`): 10 hubs scored by both; Spearman rho of null percentiles -0.27; same cosine sign 9/10; p<0.10 in both scorings in both models: 1.

| cell type | TF | mode | scGPT p all / healthy | CellOracle p all / healthy |
|---|---|---|---|---|
| brain neurons | MEF2D | overexpression | 0.069 / 0.069 | 0.029 / 0.029 |
| brain oligodendrocyte progenitor cells | ATF2 | overexpression | 0.129 / 0.337 | 0.013 / 0.025 |
| brain neurons | KLF9 | overexpression | 0.168 / 0.337 | 0.029 / 0.029 |
| brain oligodendrocyte progenitor cells | FOS | overexpression | 0.465 / 0.337 | 0.013 / 0.013 |
| brain neurons | GABPA | overexpression | 0.614 / 0.614 | 0.043 / 0.043 |
| brain oligodendrocytes | FOS | overexpression | 0.733 / 0.792 | 0.017 / 0.017 |

##### Limitations
- Zero-shot: scGPT was not fine-tuned on any perturbation data, and removing or raising one gene among ~1,200 input genes moves the embedding only a little. Benchmarks report that foundation models do not beat simple baselines at predicting perturbation effects, so this is a second, differently built model view, not stronger evidence.
- The score lives in embedding space, not gene space; it cannot say which genes would change.
- Knockout only changes cells whose input contains the TF (`frac_old_cells_with_tf`); null TFs are not matched on expression.
- Same donors, hubs and selection as CellOracle, so agreement between the two models is consistency under the same selection, not independent replication.

## 8. Candidate prioritization

_From hub TFs to bench candidates._ Folder: `analysis_results/validation_20261211_180319`

![fig9_candidates](figures/validation_fig9_candidates.png)

See [validation_plan.md](validation_plan.md).

### Decision log (`validation_decision_log.md`)

#### Validation decision log (brain) - PROPOSAL stage, nothing tested

##### Inputs
- Perturbation run: `analysis_results/perturbation_20261211_082549` (decision log read first; folder not modified).
- scGPT folder: `analysis_results/scgpt_20261211_175420` (decision log read). scGPT ran; it agrees (p<0.10 in both scorings) with **1 of 6** shortlisted candidates (neurons MEF2D). It does not change the shortlist. Same hubs/donors/selection as CellOracle, so consistency only.
- Tissue: brain only. Donors: 7 (3 young, 4 old; 1 young healthy donor). No simulation re-run, no scores recomputed.

##### Thresholds (unchanged from `prioritize_candidates.py` defaults)
- Shortlist: empirical p<0.05 against random TFs in both all-donor and healthy-only scoring, in the pre-specified mode (near-miss p<0.10 also reported). BH q<0.05 (within all hub types) is flagged as `passes_bh`.
- Result: 11 hub pairs in GRN, 10 simulated (phagocytes SKI not simulated upstream), **6 shortlisted** (all OE): OPC FOS, oligodendrocyte FOS, OPC ATF2, neuron KLF9, neuron MEF2D, neuron GABPA. 0 near-misses. **0 pass BH q<0.05** (all-donor q 0.056–0.071). Not shortlisted: astrocyte JUN (all-donor p 0.136), OPC NFIB, OPC JUND, oligodendrocyte ZBTB7A (wrong-sign cosine).
- Best-of-both nulls are lower for several candidates (per the perturbation log, e.g., oligodendrocyte FOS ~90, OPC ATF2 healthy ~66-99), so results depend on the mode choice. Each TF is counted once per cell type (FOS appears in two cell types, counted as two pairs).

##### Stress-gene flag
- Flagged AND shortlisted: FOS (OPC), FOS (oligodendrocytes), ATF2 (OPC). Also flagged but not shortlisted: JUN (astrocytes), JUND (OPC). Discussed in each plan section: possible dissection artefact; driven by the single young healthy donor. Not dropped.

##### DGIdb
- Endpoint: https://dgidb.org/api/graphql. The query script found all 5 genes already in the cache, so **no new request was made in this run**; cached query timestamps are 2026-12-10 (FOS) and 2026-12-11 08:45 UTC (others). Cache: `analysis_results/validation_cache/dgidb_cache.json`. The query did not fail.
- Per gene (interactions / approved drugs): FOS 20 / 9; ATF2 6 / 3; KLF9 0 / 0; MEF2D 1 / 1 (metformin); GABPA 8 / 5. All records are without interaction type or directionality, so no drug was matched to the predicted gain-of-function direction. An empty result for KLF9 is expected for a TF, not evidence of undruggability. Alternatives (CRISPRa, mRNA/LNP, upstream kinases) are my own reasoning, not DGIdb records.

##### Figure
- Drew the **dot grid** `fig9_candidates.png` (11 hub pairs <= 32). Note: `rf.fig_candidate_grid` merges on `cell_type`; the hubs file uses unprefixed names ("neurons") while the candidate table has the tissue prefix ("brain neurons"), so the first draw showed 0 survivors. I passed an in-memory copy of the candidate table with the "brain " prefix stripped; `candidate_table.csv` on disk is unchanged. The figure style was not changed. In the figure all dots are one grey colour (as drawn by the function). The "p<0.10" row counts the shortlist.

##### Limitations carried over
- 7 donors, 1 healthy young donor, MS and age mixed; no age effect survives FDR earlier; pseudotime does not follow age.
- Cosines are direction metrics on the same donors as the signature, not significance tests; empirical p is relative to random TFs only, null pool is small (58–79) and not matched on expression/out-degree; hubs selected for age-associated activity (selection bias).
- Healthy-only vs all-donor scores come from one network, so agreement is not replication; KO/OE are mirror images.
- Generic hg19 promoter base GRN, linear model, no feedback/protein effects. scGPT is zero-shot and in embedding space.
- Clock choices in the plan are not confirmed as validated in cultured brain cell types.
- These are computational hypotheses for bench testing, not validated and not evidence of rejuvenation. A person must review the plan before any lab work.
