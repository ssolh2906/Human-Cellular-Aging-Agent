#ST
Find genes that change with age within the same cell type, using the saved scBubbleTrees and processed samples. Then stop.

## Input
- Trees: `trees = bt.load_trees(bt.latest_run_dir())` (one tree per sample, from the bubbletree stage). Print the run_dir you use.
- Processed data: `output/processed_h5ad/Sample_<id>_processed.h5ad`. `X` is log-normalized, raw counts are in `layers['counts']`, clusters in `obs['leiden']`, the group in `obs['age_group']`.
- `data/broad/metadata.json` for age, tissue, sex, disease status and 10x chemistry.
If a tree or processed file is missing, report it and carry on with the others.

## Design
There is one sample per donor and every sample has a single age, so young vs old is always a comparison between donors. Cells are not independent replicates: the unit is the donor.
- Compare within a tissue only. Heart and brain also differ in chemistry (5' v1 vs 3' v2), so never pool them in one test.
- Age overlaps with disease (brain: the young donors are mostly MS; heart: diabetes and DCM at many ages). Run each comparison on all donors and again on healthy/normal donors only, and report both.
- With only a handful of donors per group, also check that a gene's trend holds against age as a continuous variable, not only in the binary split.

## Steps
1. **Label bubbles with cell types.** For each tree, score its bubbles with marker genes for the cell types listed in the metadata (`bt.find_profile`, `bt.plot_bubbletree(tree, color_by=<gene>)`). Store a `cell_type` per bubble and copy it to `obs['cell_type']` in the processed data. Use the same names across samples so the same cell type can be matched between donors. Leave a bubble `unknown` if no marker set fits, and flag bubbles that look like low-quality or ambient groups (low counts, no clear markers).
2. **Pseudobulk.** For each sample × cell type, sum `layers['counts']` over its cells. Drop a sample × cell type with fewer than ~20 cells and say how many you dropped. Keep a cell type only if each age group has at least 2 donors left in that tissue.
3. **Test young vs old** on the pseudobulk, within each tissue and cell type. Use a count-based donor-level method (PyDESeq2 if it is importable, otherwise normalize to CPM, log1p, and use a t-test or Mann-Whitney across donors with Benjamini-Hochberg correction). Say which method you used. Keep the log fold change, p-value, adjusted p-value and the number of donors per group.
4. **Age-associated markers.** From the results, list:
   - up with age: look in particular for senescence (e.g. CDKN1A, CDKN2A), inflammation/SASP (e.g. IL6, CXCL8, B2M, HLA genes) and stress/dysfunction genes
   - down with age: look in particular for metabolism (oxidative phosphorylation, mitochondrial genes) and proteostasis (chaperones, proteasome, autophagy)
   Mark which hits hold on the healthy-only comparison and in more than one cell type or tissue. These shared, robust hits are the input for the GRN step.
5. **Check your work.** Plot a few top genes per cell type as donor-level points by age (one point per donor), and view them. Re-check any result driven by a single donor or a single disease group.

## Keep in mind
- Do not change the trees or rebuild clusters. If a bubble mixes clearly different cell types, note it instead of re-clustering.
- Use gene symbols in all tables (`add_gene_info`).
- A single `run_python` call is limited to 600 seconds. Load one sample at a time and free it once its pseudobulk is stored.

## Stop here
This stage ends once the DE tables and marker lists are saved. Do not do GRN inference, pseudotime or perturbation.

## Finish with
Save under `analysis_results/de_markers/`:
- `celltype_labels.csv`: sample, bubble, cell_type, n_cells, the markers used
- `de_<tissue>_<cell_type>.csv`: one table per comparison (all donors and healthy only as columns or separate files)
- `age_markers.csv`: the up/down lists, with the cell types and tissues each gene was found in and whether it holds on healthy donors only

Write `analysis_results/de_markers_decision_log.md`, keeping it very short:
- how bubbles were labeled, and how many were left `unknown` or flagged
- which tissue × cell type comparisons were run, with donors per group, and which were skipped and why
- the DE method and thresholds
- what you re-ran and why

Then end with a brief summary: the run_dir used, the most robust up and down genes, and anything you are unsure about.
