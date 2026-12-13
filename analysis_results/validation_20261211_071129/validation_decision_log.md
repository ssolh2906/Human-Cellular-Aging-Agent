# Validation (Step 5) decision log

**Status.** Proposal stage. No experiment, simulation or score recomputation was run. Output folder: `analysis_results/validation_20261211_071129`. The perturbation folder was not modified.

**Inputs.** Perturbation run `analysis_results/perturbation_20261211_023734` (pipeline-specified; `perturbation_summary.csv` present; decision log read first). scGPT folder `analysis_results/scgpt_20261211_030709` (`scgpt_decision_log.md` read), passed with `--scgpt-dir`. GRN folder for hubs: `analysis_results/grn_20261211_011432` (`hub_tfs.csv`).

**Scope.** Brain and heart in scope, analysed separately. Brain hubs (21 pairs) exist but were not simulated in the perturbation stage (pseudotime skipped brain: one healthy young donor; MS confound), so there is no brain candidate. All 41 simulated pairs are heart.

**Thresholds (unchanged defaults).** Beats null: empirical p < 0.05 in both all-donor and healthy-only scoring. Near miss: both p < 0.10. BH q < 0.05 in both. Shortlist = beats null or near miss. One mode per TF per cell type (`expected_mode`).

**Result.** 41 candidate rows; **5 shortlisted** (all heart smooth muscle cells, all knockout / loss_of_function, all beat the null in both scorings, 0 near misses): KLF7, THRB, KLF12, MAFK, KLF3. **0 pass BH** (smallest q 0.138 all-donor / 0.203 healthy). 8 candidates have all-donor p<0.05; the other three (pericyte FOS, pericyte ZBTB7C, fibroblast FOS) fail healthy-only (p 0.39, 0.56, 0.88) and are not shortlisted.

**scGPT.** Ran (`scgpt_summary.csv`; 41 of the table rows have scGPT scores). scGPT agrees (both p<0.10) with **2 of the 5** shortlisted candidates: KLF7 (p 0.032/0.032) and THRB (0.032/0.032). It does not agree for KLF12 (0.516/0.742), MAFK (0.355/0.419) and KLF3 (0.290/0.355). Two non-shortlisted hubs (SMC NFIC, SOX6) are scGPT-near but not CellOracle hits. scGPT does not change the shortlist; same hubs, donors and selection, so agreement is consistency, not replication. scGPT is zero-shot, in embedding space, and CellOracle/scGPT percentile Spearman rho was only 0.35.

**Stress genes.** None of the 5 shortlisted TFs is flagged. Flagged hubs among the 41 (all not shortlisted): pericytes FOSL2 (rank 7), SMC JUNB (8), pericytes FOS (14; all-donor p 0.040 but healthy-only 0.39), pericytes NFIL3 (23), pericytes JUNB (27), SMC ATF3 (29), fibroblasts FOS (34; all-donor p 0.010 but wrong sign in healthy-only), fibroblasts EGR1 (40). Their age signal could be a tissue-handling artifact; the two all-donor p<0.05 FOS hits are also not consistent across scorings. They are retained in `candidate_table.csv`, not dropped.

**DGIdb.** Endpoint `https://dgidb.org/api/graphql`; queried 2026-12-11 (the script queried KLF7 and MAFK fresh; the other three came from the cache); cache `analysis_results/validation_cache/dgidb_cache.json`. The query succeeded. Per gene (interactions / approved drugs): KLF7 0/0 (not found); THRB 109/28; KLF12 2/2 (gimeracil, sorafenib; PRISM, no direction); MAFK 1/1 (rifampin; ClinPGx, no direction); KLF3 0/0 (not found). THRB's directional records are agonists (opposite to the predicted knockout), so no drug matches the predicted direction for any candidate. Empty results for TFs are expected and are not evidence of undruggability; feasibility comments (CRISPRi/siRNA, delivery) in the plan are my own reasoning, not DGIdb records.

**Figure.** Bar funnel `fig9_funnel.png`, not the dot grid: 65 (cell type, TF) hub pairs (> 32). Counts: 65 hubs, 41 simulated, 8 p<0.05 all-donor, 5 shortlisted, 0 BH. (Of the 65 pairs, 21 are brain pairs that were not simulated and 3 were absent from the base GRN.) Figure viewed.

**Limitations carried over.** 12 heart donors (4 young / 8 old; healthy-only 3 vs 3; scGPT SMC 4 vs 4); weak age signals; nominal hubs (no BH-significant regulon); hubs selected by age-associated activity and their targets placed in the gene space, so beating random TFs is partly selection; null TFs not matched on expression/out-degree; healthy-only score from a network fitted on all donors; SMC pseudotime root unstable; generic hg19 promoter GRN, linear model, no feedback/protein effects; KO/OE mirror images; the three KLF candidates may share motifs. No clock is confirmed for cultured SMCs. These are computational hypotheses to be reviewed and run by a person, not evidence of rejuvenation.

**Outputs.** `candidate_table.csv`, `candidate_genes.txt`, `dgidb_summary.csv`, `dgidb_interactions.csv`, `dgidb_gene_categories.csv`, `fig9_funnel.png`, `validation_plan.md`, this log.
