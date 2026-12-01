#ST
Take every sample from its raw `.h5ad` through to a saved scBubbleTree, then stop.

## Input
`data/converted_h5ad_data/Sample_<id>.h5ad`, one per sample in `data/broad/metadata.json` (20 donors: heart and brain, 10x 5' and 3', healthy and diseased). X holds raw counts. If a file is missing, report it and carry on with the others.

## Steps
1. Survey first: read the metadata and inspect a few samples, covering both tissues. Get gene symbols with `add_gene_info`.
2. For each sample: QC, normalization, log1p, highly variable genes, PCA, neighbors, Leiden clustering. You choose the QC thresholds and clustering resolution from what the data shows, and they may differ by tissue or sample. Do not integrate samples; each one gets its own tree.
3. Define a young/old grouping from the donor ages and store it in `obs['age_group']`, along with your reasoning. Tissue and disease status differ between donors, so note how they overlap with age.
4. Build and save the tree: `tree = bt.build_bubbletree(adata, name="Sample_<id>", group_cols=["age_group"])`, then `bt.save_tree(tree, run_dir)`. Create `run_dir = bt.make_run_dir()` once, print it, and reuse it for every sample so all trees land in one folder, even if the kernel restarts.
5. Save the processed data as `output/processed_h5ad/Sample_<id>_processed.h5ad`.
6. Check your work: view the tree plots for at least one sample per tissue, plus any sample whose numbers look unusual (few cells kept, one bubble holding most cells, very many or very few bubbles). Re-run with new parameters when a result looks wrong.

## Keep in mind
- `adata.X` must stay log-normalized over all genes when you build the tree, because later steps compare genes across trees. Keep raw counts in `layers['counts']`. Run PCA on the highly variable genes without subsetting or scaling `adata.X` in place.
- Settle your approach on a few samples, then write one function and run it over the rest in batches. A single `run_python` call is limited to 600 seconds. Free each sample from memory once it is saved.
- Exclude a sample only if it fails QC outright, and report why.

## Stop here
This stage ends once the trees are saved. Do not do differential expression, marker gene or cell type analysis, cross-sample comparison (`find_profile`, `astar_path`), GRN inference, pseudotime or perturbation.

## Finish with
Once the work is final, call `save_pipeline_script` with one standalone script that reproduces this run's outputs (the parameters you settled on, not your earlier attempts). Do not call it before the analysis is complete.

Write `{results_dir}/bubbletree_decision_log.md`, keeping it very short:
- the young/old grouping and why
- one table row per sample: age, tissue, cells before and after QC, QC thresholds, resolution, number of bubbles, status
- what you re-ran and why

Then end with a brief summary: the `run_dir` path, any failed or excluded samples, and anything you are unsure about.
