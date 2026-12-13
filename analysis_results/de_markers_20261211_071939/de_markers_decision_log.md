# DE markers decision log (brain)

Trees: `/app/analysis/bubbletree_20261211_071839` (the folder named in the bubbletree log; `bt.latest_run_dir()` gave the same). QC/bubbletree results folders: qc_20261211_071323, bubbletree_20261211_071828. 7 brain samples, all trees and processed files present.

## Labeling
Bubble = Leiden cluster. Each bubble scored by mean z-scored log expression of marker sets (astrocytes, oligodendrocytes, OPC, neurons, phagocytes/microglia, endothelial, stromal, T, B), checked by hand on ambiguous bubbles, and two trees viewed. Cell types are written to `obs['cell_type']` in the processed files. 83 bubbles: 42 neurons, 13 oligodendrocytes, 7 OPC, 7 astrocytes, 6 phagocytes, 1 endothelial, **7 unknown** (mixed glia / neuron+glia / mixed vascular). 16 bubbles flagged (7 unknown, plus low counts, high mt, or ambient oligodendrocyte RNA; see `flag` column).
Caveats: AQP4, SNAP25, P2RY12, OLIG2, CD3D, CD79B were absent from the processed data, so markers are weaker. Oligodendrocytes are labelled "oligodendrocytes" (the metadata only lists "gila cells"). Excitatory and inhibitory neurons are merged as "neurons". No real T or B cells found (the lymphoid scores came from vascular bubbles). Stromal cells: no clean bubble. Phagocytes show ambient PLP1.

## Comparisons
Pseudobulk = summed raw counts per sample x cell type. No sample x cell type had <20 cells (0 dropped); unknown bubbles excluded.
| cell type | young | old | status |
|---|---|---|---|
| astrocytes, neurons, OPC, oligodendrocytes | 3 | 4 | tested |
| phagocytes | 2 | 4 | tested (3458 has no phagocyte bubble; both young are MS) |
| endothelial cells | 1 | 0 | skipped (<2 donors per group) |
Healthy donors: young = 1 (3458), old = 3 (3460, 3455, 3450). Young = 2 MS + 1 healthy; old = 1 MS + 3 healthy. **Healthy-only PyDESeq2 models were NOT run**: only 1 healthy young donor, below the 2-per-group rule. So no `_healthy.csv` files exist. Instead I report a descriptive check: does the old-vs-young direction in healthy donors (3 vs 1) match (`holds_healthy_donors_direction`). This is weak.

## Method
PyDESeq2 `~age_group`, contrast old vs young, genes with <10 total counts dropped, no failures. Marker list = nominal p<0.05 and |log2FC|>=0.5 and baseMean>=10, kept if padj<0.1 in one cell type, or found in >=2 cell types in the same direction, or in a known function group. Also per gene: Spearman vs continuous age, leave-one-donor-out direction, healthy-direction. `robust_shared` = >=2 cell types, continuous age and leave-one-out agree, healthy direction agrees in >=2 types, no confound caveat (149 genes: 125 down, 24 up). Very few genes pass padj<0.05 (3-5 per cell type), so most hits are nominal only (`padj_tier`).
Category was assigned by gene-name rules from known function (not by direction); unmatched genes = `other`.

## Marker counts (age_markers.csv)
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

## Re-runs
Labels were revised once after checking markers by hand (lymphoid scores moved to vascular/neuron bubbles; mixed glia -> unknown). The category rules were tightened once (ribosomal/translation genes moved to `other`). Fig 3 uses a heart-only colour palette, so most brain types show as "other" (style not changed). Figure genes were top-6 by p-value without caveat genes; PLP1 in phagocytes is ambient RNA.
