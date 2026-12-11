#ST
Cluster each QC'd sample and build one scBubbleTree per sample, then stop.

## Input
- `output/processed_h5ad/Sample_<id>_processed.h5ad`, one per sample, from the qc stage: `X` is log-normalized over all genes, raw counts are in `layers['counts']`, PCA in `obsm['X_pca']`, the neighbor graph and UMAP are computed, gene symbols in `var['symbol']`, donor metadata (age, tissue, sex, disease_status) in `obs`.
- The newest `analysis_results/qc_<YYYYMMDD_HHMMSS>/qc_decision_log.md`: the QC choices and any excluded samples. Read it first and print the folder you use.
- `data/broad/metadata.json`: age, tissue, sex and disease status per donor.
If a processed file is missing, report it and carry on with the others.

## Steps
1. **Cluster:** Leiden on the existing neighbor graph into `obs['leiden']` (`random_state=0`). Each cluster becomes one bubble, so choose the resolution with the tree in mind; it may differ by sample. Print the cluster sizes.
2. **Age groups:** define a young/old grouping from the donor ages and store it in `obs['age_group']` (values `young` and `old`), along with your reasoning. Tissue and disease status differ between donors, so note how they overlap with age. With more than one tissue in the run scope, define the grouping separately per tissue, since each tissue has its own donors and age range. Save the grouping to `{results_dir}/age_groups.csv`, one row per donor: `sample` (`Sample_<id>`), `age`, `tissue`, `age_group`, `age_cut` (the youngest age counted as old, same value in every row of a tissue; leave it empty if the split is not a single age cut). Later stages and the report figures read the split from this file, so it must match `obs['age_group']` exactly.
3. **Build and save the tree** for each sample: `tree = bt.build_bubbletree(adata, name="Sample_<id>", group_cols=["age_group"])`, then `bt.save_tree(tree, run_dir)`. Create `run_dir = bt.make_run_dir()` once, print it, and reuse it for every sample so all trees land in one folder, even if the kernel restarts. Do not integrate samples; each one gets its own tree.
4. **Save** `obs['leiden']` and `obs['age_group']` back into the same processed file, so later stages can use them.
5. **Check your work:** view the tree plots for at least one sample per tissue, plus any sample whose numbers look unusual (one bubble holding most cells, very many or very few bubbles). Re-run Leiden with a new resolution and rebuild the tree when a result looks wrong. Do not redo QC, normalization or the PCA here.

## Keep in mind
- Do not change `X`, `layers['counts']` or the PCA; later steps compare genes across trees.
- Settle your approach on a few samples, then write one function and run it over the rest in batches. A single `run_python` call is limited to 600 seconds. Free each sample from memory once it is saved.

## Stop here
This stage ends once the trees are saved. Do not do differential expression, marker gene or cell type analysis, cross-sample comparison (`find_profile`, `astar_path`), GRN inference, pseudotime or perturbation.

## Finish with
Once the work is final, call `save_pipeline_script` with one standalone script that reproduces this run's outputs (the parameters you settled on, not your earlier attempts). It starts from the processed files. Do not call it before the analysis is complete.

Draw the report figure of the donors with your grouping, once per tissue in the run scope, and view it:
```python
donors = rf.load_donors(tissue="<tissue>", age_groups=rf.read_age_groups("{results_dir}"))
rf.fig_donors(donors, "{results_dir}/fig1_donors_<tissue>.png")
```

Write `{results_dir}/bubbletree_decision_log.md`, keeping it very short:
- the young/old grouping and why
- one table row per sample: age, tissue, age group, resolution, number of bubbles, share of cells in the largest bubble, status
- what you re-ran and why

Then end with a brief summary: the `run_dir` path, any failed samples, and anything you are unsure about.
