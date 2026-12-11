# HH
Prioritize the perturbation candidates and write a proposed laboratory validation plan (Step 5 in `docs/TASKS.md`). This stage does no new simulation and no wet-lab work: it filters existing results, checks druggability in DGIdb, and writes a plan that a person still has to review and run.

## Required inputs and checks

- Use the newest completed `analysis_results/perturbation_<stamp>/` folder that contains `perturbation_summary.csv`. Print the path you chose and read that run's `perturbation_decision_log.md` before anything else: it records the donor counts, the limitations and which scores are sensitivity checks rather than independent evidence. Carry those limitations into this stage's outputs.
- Never write into, or edit, the perturbation results folder. Everything this stage produces goes in `{results_dir}`.
- The processed `.h5ad` files are not needed here. Do not re-run CellOracle, SCENIC, Palantir or any perturbation simulation, and do not recompute scores.
- DGIdb is queried over the internet (`https://dgidb.org/api/graphql`). If the query fails, say so plainly and continue with the rest of the stage: an unreachable database is not a finding about a gene.

## Model and interpretation

The perturbation scores are exploratory direction-of-change metrics from one linear simulation, with few donors (take the counts from the perturbation decision log) and a generic hg19 promoter base GRN. Even a candidate that passes BH correction is a hypothesis for the bench, not a result. Write it that way in every output, and never describe a candidate as validated, rejuvenating or a drug target.

Count each TF once per cell type, in its pre-specified mode only (`expected_mode`). KO and OE are mirror images of the same linear model (`ko_oe_effect_correlation` is about -1), so never present them as two pieces of support. The all-donor and healthy-only scores come from one network fitted on all donors, so agreement between them is consistency, not replication.

Flag immediate-early and dissociation-stress TFs (FOS/FOSL/JUN/EGR/ATF/NR4A/KLF2/4/6/IER2/NFIL3). Their expression changes within minutes of tissue handling, so an age-associated signal in them may be a dissection or protocol artifact. `prioritize_candidates.py` sets a `stress_gene` column; discuss it for every flagged candidate rather than dropping it silently.

Most transcription factors have no direct small-molecule drug. An empty DGIdb result for a TF is the expected answer, not a failure and not evidence that the gene is undruggable in principle. Where there is no drug, say what is feasible instead: CRISPRi or RNAi for a predicted knockout, CRISPRa or mRNA/LNP delivery for a predicted over-expression, or a tractable upstream kinase or receptor. Mark anything you infer about delivery or feasibility, rather than drug records, as your own reasoning.

## Execution

1. Pick the perturbation run and print its path. Read its decision log.
2. Build the candidate table:

   ```bash
   python src/07_validation/prioritize_candidates.py \
     --perturbation-dir analysis_results/perturbation_<stamp> \
     --output {results_dir}
   ```

   If this pipeline run has a `scgpt` folder with `scgpt_summary.csv`, add `--scgpt-dir <scgpt folder>`, and read its `scgpt_decision_log.md` first. It adds the same hubs' scores from the scGPT foundation model (`scgpt_*` columns, `scgpt_near`). They do not change the shortlist: report them next to CellOracle as a second, differently built model view. Both models share the hubs, donors and selection, so agreement is consistency, not replication. Without a scgpt folder, say in the log that scGPT did not run.

   It writes `candidate_table.csv` (every hub TF, ranked, with `beats_null_both`, `near_miss`, `passes_bh`, `stress_gene`, `shortlist`, `lab_direction`) and `candidate_genes.txt` (the shortlist's unique symbols). Read both. Do not change the thresholds unless the task text asks you to; if you do, record the change and the reason.
3. Query DGIdb for the shortlist. If `candidate_genes.txt` is empty, skip this step: no DGIdb files are written, and the decision log says so.

   ```bash
   python src/07_validation/query_dgidb.py \
     --genes-file {results_dir}/candidate_genes.txt \
     --output {results_dir}
   ```

   It writes `dgidb_summary.csv`, `dgidb_interactions.csv` and `dgidb_gene_categories.csv`, and caches the raw responses in `analysis_results/validation_cache/dgidb_cache.json` so a re-run needs no internet. Add `--refresh` only to deliberately re-query. Report per gene how many interactions and approved drugs were found, including the zeros.
4. Write `{results_dir}/validation_plan.md`: a short shared preamble, then one section per shortlisted candidate (cell type × TF), in the table's rank order. With an empty shortlist, write only the preamble and why nothing was shortlisted. Title the document as a proposal and repeat on each section that it is untested. Each section covers:
   - the computational evidence, with the numbers: pre-specified mode, both cosines, both empirical p values, both BH q values, the stress-gene flag if set, and the scGPT p values if scGPT ran (agree or not);
   - the perturbation to run, matched to the predicted direction (CRISPRi or RNAi for `loss_of_function`, CRISPRa or mRNA for `gain_of_function`), plus any DGIdb drug whose directionality matches, and the controls (non-targeting guide or scrambled siRNA, and a TF already known in the literature where one fits);
   - the cell model from the candidate's tissue, with the donor age range and passage, e.g. primary aged human cardiac fibroblasts for a heart fibroblast candidate, primary aged human cardiac microvascular endothelial cells for a heart endothelial one, or primary human astrocytes or iPSC-derived microglia for a brain candidate, and say which tissue from this project's donors the simulation was fitted on;
   - readouts: a transcriptomic aging clock and/or an epigenetic (methylation) clock, senescence markers (CDKN1A/CDKN2A, SA-beta-gal, SASP cytokines), and whether the predicted young-minus-old gene shift from `perturbation_gene_effects_<tag>.csv` is recovered;
   - a feasibility note: delivery, expected effect size given the weak computational signal, and what result would make the candidate worth pursuing or dropping. Name the clocks you propose and say whether each has been validated in the cell type you are proposing, or that you could not confirm it.
5. Draw one report figure of how many candidates survive each step, and view it. `hub_tfs.csv` comes from the GRN folder named in the perturbation decision log. Count the (cell type, TF) hub pairs with `len(rf._hub_pairs(hubs))`; this is the largest count in the figure.
   - At most `rf.GRID_MAX_CANDIDATES` (32) pairs: draw the dot grid, one dot per candidate, with the shortlist named:
     ```python
     hubs = pd.read_csv("<grn folder>/hub_tfs.csv")
     rf.fig_candidate_grid(hubs, pd.read_csv("{results_dir}/candidate_table.csv"), "{results_dir}/fig9_candidates.png")
     ```
   - More than 32 pairs: the grid gets too wide, so draw the bar funnel instead:
     ```python
     rf.fig_candidate_funnel(hubs, pd.read_csv("<perturbation folder>/perturbation_summary.csv"),
                             pd.read_csv("{results_dir}/candidate_table.csv"), "{results_dir}/fig9_funnel.png")
     ```
   Say in the decision log which of the two you drew and the pair count.
6. Write `{results_dir}/validation_decision_log.md`: the perturbation run used, the scgpt folder used (or that scGPT did not run) and how many shortlisted candidates scGPT agrees with, the thresholds, how many candidates were shortlisted and why, the DGIdb endpoint, query date and cache path, per-gene drug counts, which candidates carry the stress-gene flag, and the limitations carried over from the perturbation stage.

## Outputs

In `{results_dir}`: `candidate_table.csv`, `candidate_genes.txt`, `dgidb_summary.csv`, `dgidb_interactions.csv`, `dgidb_gene_categories.csv` (only with a non-empty shortlist), `fig9_candidates.png` (or `fig9_funnel.png` above 32 hub pairs), `validation_plan.md`, `validation_decision_log.md`. The raw DGIdb responses are cached outside the run folder, in `analysis_results/validation_cache/dgidb_cache.json`.

No pipeline script needs to be saved: `prioritize_candidates.py` and `query_dgidb.py` are the fixed reproducible scripts for this stage.

## Finish

Say which perturbation run you read, how many candidates were shortlisted, what DGIdb returned for each (zeros included), and that the plan is an untested proposal for laboratory work. Do not claim any candidate is validated, significant after correction, or ready for a trial. If the DGIdb query failed, say which step is missing and what to re-run.
