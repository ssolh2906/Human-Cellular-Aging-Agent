#ST
Build one scBubbleTree per preprocessed sample, then stop.

## Input
- `output/processed_h5ad/Sample_<id>_processed.h5ad`, one per sample, from the preprocess stage: `X` is log-normalized over all genes, raw counts are in `layers['counts']`, PCA in `obsm['X_pca']`, clusters in `obs['leiden']`, gene symbols in `var['symbol']`, donor metadata (age, tissue, sex, disease_status) in `obs`.
- The newest `analysis_results/preprocess_<YYYYMMDD_HHMMSS>/preprocess_decision_log.md`: the QC choices and any excluded samples. Read it first and print the folder you use.
- `data/broad/metadata.json` (20 donors: heart and brain, healthy and diseased).
If a processed file is missing, report it and carry on with the others.

## Steps
1. Define a young/old grouping from the donor ages and store it in `obs['age_group']`, along with your reasoning. Tissue and disease status differ between donors, so note how they overlap with age.
2. Build and save the tree for each sample: `tree = bt.build_bubbletree(adata, name="Sample_<id>", group_cols=["age_group"])`, then `bt.save_tree(tree, run_dir)`. Create `run_dir = bt.make_run_dir()` once, print it, and reuse it for every sample so all trees land in one folder, even if the kernel restarts. Do not integrate samples; each one gets its own tree.
3. Write `obs['age_group']` back into the same processed file, so later stages can use it.
4. Check your work: view the tree plots for at least one sample per tissue, plus any sample whose numbers look unusual (one bubble holding most cells, very many or very few bubbles). If a tree shows the clustering is clearly wrong for that sample, you may re-run Leiden with a new resolution on the existing neighbor graph, save it to the processed file, and rebuild that tree. Do not redo QC or normalization here.

## Keep in mind
- Do not change `X`, `layers['counts']` or the PCA; later steps compare genes across trees.
- Write one function and run it over the samples in batches. A single `run_python` call is limited to 600 seconds. Free each sample from memory once it is saved.

## Stop here
This stage ends once the trees are saved. Do not do differential expression, marker gene or cell type analysis, cross-sample comparison (`find_profile`, `astar_path`), GRN inference, pseudotime or perturbation.

## Finish with
Once the work is final, call `save_pipeline_script` with one standalone script that reproduces this run's outputs (the parameters you settled on, not your earlier attempts). It starts from the processed files. Do not call it before the analysis is complete.

Write `{results_dir}/bubbletree_decision_log.md`, keeping it very short:
- the young/old grouping and why
- one table row per sample: age, tissue, age group, number of bubbles, share of cells in the largest bubble, resolution if you changed it, status
- what you re-ran and why

Then end with a brief summary: the `run_dir` path, any failed samples, and anything you are unsure about.
