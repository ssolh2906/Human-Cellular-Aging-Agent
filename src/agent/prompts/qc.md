#HH
#ST
Take every sample from its raw `.h5ad` to a quality-controlled, normalized `.h5ad` with a PCA and neighbor graph, then stop.

## Input
`data/converted_h5ad_data/Sample_<id>.h5ad`, one per sample in `data/broad/metadata.json` (tissues, 10x chemistries and disease status may differ between donors), written by the preprocess stage. `var_names` are Ensembl IDs; donor metadata (age, sex, tissue, disease_status, format) is already in `obs`. If a file is missing, report it and carry on with the others.

## Steps
1. **Inspect** before changing anything. Read the metadata and `inspect_h5ad` a few samples covering both tissues and both 10x formats: the range of `X` (integer counts, or already normalized or scaled with negative values?), existing `obs` QC columns, `layers`, `obsm` and `uns`. If a sample is already filtered or normalized, do not filter, normalize or log it again; report what you found and carry on from that state.
2. **Gene symbols:** `add_gene_info(adata)` adds `var['symbol']`, `var['chrom']` and `var['is_mt']`.
3. **Quality control:**
   - Compute QC metrics: mitochondrial (`var['is_mt']`), ribosomal (`RPS`/`RPL` symbols) and hemoglobin (`HBA`/`HBB` symbols) genes.
   - Filter low-quality cells and rarely detected genes (e.g. genes in fewer than 3 cells). Choose the thresholds (genes per cell, counts per cell, mito fraction) from the distributions, not from a fixed rule. They may differ by tissue or format; heart cardiomyocytes, for example, carry much more mitochondrial RNA than most cells.
   - Plot the QC distributions with your chosen cut-offs and view them for at least one sample per tissue before you settle.
   - **Doublets:** after the cell filter, run Scrublet through scanpy on each sample's raw integer counts, before normalizing: `sc.pp.scrublet(adata, random_state=0)`. It adds `obs['doublet_score']` and `obs['predicted_doublet']`. Remove the predicted doublets and keep both columns. Run it on samples that came already filtered too. If a sample gets an implausible doublet rate (e.g. above ~20%), look at its score histogram before removing cells and report it. Do not use another doublet tool.
4. **Normalize:** copy the raw counts to `layers['counts']`, then normalize total counts per cell to 10,000 and log1p.
5. **Reduce:** highly variable genes, PCA on them (`random_state=0`), neighbor graph, UMAP (`random_state=0`). You choose the number of PCs and neighbors from what the data shows (e.g. the PCA variance ratio plot); they may differ by sample.
6. **Save** to `output/processed_h5ad/Sample_<id>_processed.h5ad` with `compression="gzip"`. Never modify the input file.
7. **Verify:** reload at least one saved file per tissue and confirm it has integer counts in `layers['counts']`, log-normalized `X` over all genes, `obsm['X_pca']`, the neighbor graph, `obsm['X_umap']`, `var['symbol']` and the donor metadata columns in `obs`.

## Keep in mind
- `adata.X` must stay log-normalized over all genes: later stages compare genes across samples and build pseudobulk from `layers['counts']`. Do not subset to the highly variable genes or scale `adata.X` in place; run PCA on the highly variable genes without changing `X`.
- Existing annotation columns in `obs` must stay unchanged.
- Settle your approach on a few samples, then write one function and run it over the rest in batches. A single `run_python` call is limited to 600 seconds. Free each sample from memory once it is saved.
- Exclude a sample only if it fails QC outright, and report why.

## Stop here
This stage ends once every processed file is saved. Do not cluster (the bubbletree stage picks the clustering), define age groups, build bubbletrees, label cell types, or do differential expression, GRN inference, pseudotime or perturbation.

## Finish with
Once the work is final, call `save_pipeline_script` with one standalone script that reproduces this run's outputs (the parameters you settled on, not your earlier attempts). Do not call it before the analysis is complete.

Save `{results_dir}/qc_summary.csv`, one row per sample: `sample`, `age`, `tissue`, `format`, `cells_before`, `doublets_removed`, `cells_after`, `genes_kept`, `status`.

Draw the report figure for the samples in the run scope, then view it (the donor figure, fig1, comes in the bubbletree stage, once young/old is defined):
```python
donors = rf.load_donors(tissue=[<the run scope's tissues>])  # those donors from metadata.json
rf.fig_qc_cells(pd.read_csv("{results_dir}/qc_summary.csv"), donors, "{results_dir}/fig2_qc_cells.png")
```

Write `{results_dir}/qc_decision_log.md`, keeping it very short:
- one table row per sample: age, tissue, format, cells before and after QC, doublets removed, genes kept, QC thresholds, PCs, status
- steps you skipped and why (e.g. a sample was already normalized)
- what you re-ran and why

Then end with a brief summary: any failed or excluded samples, and anything you are unsure about.
