# DE markers decision log (heart only)

Trees: run_dir `/app/analysis/bubbletree_20261209_022345` (from the bubbletree log; 20 trees, 7 brain skipped -> 13 heart donors, none missing). Processed files now also carry `obs['cell_type']`.

## Cell-type labels
- Each bubble scored on marker sets for the metadata cell types (z-scored mean of set genes across bubbles; set must be on in >=15% of cells). Best set wins; `unknown` if best z < 1. T and NK merged to `t/nk cells` (they cluster together). Checked with a TNNT2 tree plot (1931).
- 166 bubbles: 3 `unknown` (high counts, no markers; possible doublet/ambient), 23 flagged in total (20 with <30 cells, e.g. tiny `neurons` bubbles that are probably glia/Schwann, 4 macrophage bubbles mixed with monocytes, 1 cardiomyocyte mixed with adipocyte). No bubble re-clustered.

## Comparisons (old vs young; young = <55, as in bubbletree stage)
- Pseudobulk = summed raw counts per sample x cell type. 3 sample x cell type dropped (<20 cells: 1933 neurons, 1935 neurons, 1950 mast cells).
- All donors (young/old): cardiomyocytes, endocardial, endothelial, fibroblasts, macrophages, pericytes 6/7; smooth muscle 4/3; t/nk 6/6; neurons 5/5; lymphatic 3/5; mast 3/3; monocytes 2/3.
- Healthy only (normal donors 39,40,44 vs 68,71,75): 3/3 for cardiomyocytes, endocardial, endothelial, fibroblasts, macrophages, pericytes, neurons, t/nk; smooth muscle 3/2.
- Skipped: adipocytes (no young donor), unknown; healthy-only for lymphatic (1/2), mast (2/1), monocytes (1/1).

## Method
- PyDESeq2, `~age_group`, contrast old vs young, healthy-only as a separate fit. Genes kept: >=10 total counts and >0 in >=4 donors. BH padj.
- Candidates: p<0.01 (all donors) or padj<0.1 (either model), baseMean>=20. "Healthy holds" = same sign and p<0.05 in healthy-only. "Continuous ok" = same-sign Spearman |rho|>=0.5 of log CPM vs age, in all and in healthy donors. "Robust" (age_markers.csv) = healthy holds + continuous ok in >=2 cell types.
- Figure genes also had to keep their direction when any one donor was left out.

## Re-runs / checks
- First label scoring (clipped z only) gave B-cell/neuron labels driven by one gene (e.g. CD79B in endothelium); re-did with the 15% expression rule.
- Excluded unmapped Ensembl IDs from the figure genes.
- Per-donor plots checked: COL25A1 (cardiomyocytes) is driven mostly by one donor (68), and CYP7B1 by the young diseased donor 27; treat as weak.

## Caveats
- Very little power (3 vs 3 healthy donors): few padj<0.1 hits (0-30 per cell type). Most evidence is nominal.
- Healthy-only OXPHOS/mito genes go UP with age in many cell types (opposite to expectation); likely a technical or composition shift in 3 vs 3 donors, not a biological finding. No senescence/SASP gene (CDKN1A, CDKN2A, IL6, CXCL8) was a consistent hit.
