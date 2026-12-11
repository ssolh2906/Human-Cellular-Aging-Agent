#ST
Find genes that change with age within the same cell type, for each tissue in the run scope (see Run scope below), using the saved scBubbleTrees and processed samples. Then stop.

With more than one tissue, run every step below separately per tissue: a cell type is matched between donors of the same tissue only.

## Input
- Trees: `trees = bt.load_trees(bt.latest_run_dir())` (one tree per sample, from the bubbletree stage). Print the run_dir you use.
- Processed data: `output/processed_h5ad/Sample_<id>_processed.h5ad`. `X` is log-normalized, raw counts are in `layers['counts']`, clusters in `obs['leiden']`, the group in `obs['age_group']`.
- `data/broad/metadata.json` for age, tissue, sex, disease status and 10x chemistry.
If an in-scope tree or processed file is missing, report it and carry on with the others.

## Design
There is one sample per donor and every sample has a single age, so young vs old is always a comparison between donors. Cells are not independent replicates: the unit is the donor.
- Age may overlap with disease. Check in the metadata which diseases appear at which ages, and print the healthy donors in each age group (`disease_status` `normal` in heart, `healthy` in brain: the tissues use different words). Run each comparison on all donors and again on healthy donors only, and report both.
- With only a handful of donors per group, also check that a gene's trend holds against age as a continuous variable, not only in the binary split.

## Steps
1. **Label bubbles with cell types.** For each tree, score its bubbles with marker genes for the cell types listed in the metadata (`bt.find_profile`, `bt.plot_bubbletree(tree, color_by=<gene>)`). Store a `cell_type` per bubble and copy it to `obs['cell_type']` in the processed data. Use the same names across samples so the same cell type can be matched between donors. Leave a bubble `unknown` if no marker set fits, and flag bubbles that look like low-quality or ambient groups (low counts, no clear markers).
2. **Pseudobulk.** For each sample × cell type, sum `layers['counts']` over its cells. Drop a sample × cell type with fewer than ~20 cells and say how many you dropped. Keep a cell type only if each age group has at least 2 donors left.
3. **Test young vs old** on the pseudobulk, within each cell type, with PyDESeq2 (installed in your env). Pass the raw summed counts (donors × genes, integers, not CPM or log), one row per donor:
   ```python
   from pydeseq2.dds import DeseqDataSet
   from pydeseq2.ds import DeseqStats
   dds = DeseqDataSet(counts=counts, metadata=meta, design="~age_group", quiet=True)
   dds.deseq2()
   stats = DeseqStats(dds, contrast=["age_group", "old", "young"], quiet=True)
   stats.summary()
   res = stats.results_df  # baseMean, log2FoldChange, lfcSE, stat, pvalue, padj (BH)
   ```
   Fit the healthy-only comparison as a separate model on the healthy donors only. Before fitting, drop genes with very low counts (e.g. fewer than 10 counts in total). If PyDESeq2 fails to import or fit, report the error and stop; do not fall back to another test. Keep the log fold change, p-value, adjusted p-value and the number of donors per group.
4. **Age-associated markers.** From the results, list:
   - up with age: look in particular for senescence (e.g. CDKN1A, CDKN2A), inflammation/SASP (e.g. IL6, CXCL8, B2M, HLA genes) and stress/dysfunction genes
   - down with age: look in particular for metabolism (oxidative phosphorylation, mitochondrial genes) and proteostasis (chaperones, proteasome, autophagy)
   Give every listed gene one `category` by its known function: `senescence`, `inflammation/SASP`, `stress/dysfunction`, `metabolism/OXPHOS`, `proteostasis`, or `other` when none fits. Do not infer the category from the direction of change.
   Mark which hits hold on the healthy-only comparison and in more than one cell type. These shared, robust hits are the input for the GRN step.
5. **Check your work.** For each cell type that was tested, plot up to 6 top genes as donor-level points by age with `rf.fig_genes_by_age` (see Finish with), and view them. Re-check any result driven by a single donor or a single disease group.

## Keep in mind
- Do not change the trees or rebuild clusters. If a bubble mixes clearly different cell types, note it instead of re-clustering.
- Use gene symbols in all tables (`add_gene_info`).
- A single `run_python` call is limited to 600 seconds. Load one sample at a time and free it once its pseudobulk is stored.

## Stop here
This stage ends once the DE tables and marker lists are saved. Do not do GRN inference, pseudotime or perturbation.

## Finish with
Once the work is final, call `save_pipeline_script` with one standalone script that reproduces this run's outputs (the parameters you settled on, not your earlier attempts). Do not call it before the analysis is complete.

Save under `{results_dir}/`:
- `celltype_labels.csv`: sample, tissue, bubble, cell_type, n_cells, the markers used
- `de_<tissue>_<cell_type_tag>.csv` (all donors) and `de_<tissue>_<cell_type_tag>_healthy.csv` (healthy only), e.g. `de_heart_endocardial_cells.csv`: PyDESeq2's `results_df` columns (`baseMean`, `log2FoldChange`, `lfcSE`, `stat`, `pvalue`, `padj`) plus `symbol`, `n_young`, `n_old`. Use a file-safe tag (e.g. `endocardial_cells`).
- `age_markers.csv`: the up/down lists, with `tissue`, `category` (no empty values), the cell types each gene was found in and whether it holds on healthy donors only
- `donor_cpm_top_genes.csv`: long table `sample`, `tissue`, `cell_type`, `gene`, `value` (pseudobulk CPM of that gene in that cell type, one row per donor) for the genes in the per-cell-type figures

Draw the report figures per tissue and view them. `labels` is that tissue's rows of `celltype_labels.csv`; for each cell type that was tested, `de` is its all-donor DE table and `values` its rows of `donor_cpm_top_genes.csv`:
```python
donors = rf.load_donors(tissue="<tissue>", age_groups=rf.read_age_groups("<bubbletree results folder>"))  # its age_groups.csv
rf.fig_celltype_composition(labels, donors, "{results_dir}/fig3_celltype_composition_<tissue>.png")
rf.fig_volcano(de, "<tissue> <cell type>", "{results_dir}/fig4_volcano_<tissue>_<cell_type_tag>.png")
rf.fig_genes_by_age(values, donors, "<tissue> <cell type>", "{results_dir}/fig5_genes_<tissue>_<cell_type_tag>.png")
```

Write `{results_dir}/de_markers_decision_log.md`, keeping it very short:
- how bubbles were labeled, and how many were left `unknown` or flagged
- which cell type comparisons were run, with donors per group, and which were skipped and why
- the DE method and thresholds
- a table of marker counts by direction (up/down) and category, with a few example genes each
- what you re-ran and why

Then end with a brief summary: the run_dir used, the most robust up and down genes, and anything you are unsure about.
