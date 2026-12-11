# Validation (Step 5) decision log: PROPOSAL stage, nothing tested

**Perturbation run used:** `analysis_results/perturbation_20261211_023734` (has `perturbation_summary.csv`; decision log read first; folder not modified). Pipeline run 20261211_004759. Output: `analysis_results/validation_20261211_150608`.
**scGPT:** `analysis_results/scgpt_20261211_145134` (decision log read; passed via `--scgpt-dir`). scGPT scored 26 hubs (heart cardiomyocytes, fibroblasts, SMC; endothelial, macrophages, pericytes failed). It agrees (both p<0.10) with 2 of 5 shortlisted candidates (KLF7, THRB). It does not change the shortlist. Agreement is consistency, not replication (same hubs, donors, selection).

**Thresholds (script defaults, unchanged):** alpha 0.05, near-miss 0.10. Shortlist = empirical p below the threshold in both all-donor and healthy-only scoring (beats_null_both or near_miss). passes_bh = BH q<0.05 in both.
**Counts:** 65 hub pairs (brain and heart) -> 41 simulated (heart only; brain not simulated, 3 hubs absent from the base GRN, others skipped) -> 8 with all-donor p<0.05 -> **5 shortlisted** (all beat the null in both scorings, 0 near-misses) -> **0 pass BH** (best q 0.138 all-donor, 0.203 healthy). Shortlist: heart smooth muscle cells KLF7, THRB, KLF12, MAFK, KLF3 (all knockout / loss_of_function).
**Figure:** the bar funnel `fig9_funnel.png` (65 hub pairs > 32, so the dot grid was not used). Viewed.

**DGIdb:** endpoint https://dgidb.org/api/graphql. This run made no new requests: all five genes were already in `analysis_results/validation_cache/dgidb_cache.json` (cached earlier, query dates below, none today's re-query). No query failure occurred. Per gene:
- KLF7: found_in_dgidb=False, interactions=0, approved drugs=0, queried_at 2026-12-11T07:11:39+0000
- THRB: found_in_dgidb=True, interactions=109, approved drugs=28, queried_at 2026-12-10T03:03:39+0000
- KLF12: found_in_dgidb=True, interactions=2, approved drugs=2, queried_at 2026-12-10T03:03:39+0000
- MAFK: found_in_dgidb=True, interactions=1, approved drugs=1, queried_at 2026-12-11T07:11:39+0000
- KLF3: found_in_dgidb=False, interactions=0, approved drugs=0, queried_at 2026-12-10T00:24:00+0000
Zeros (KLF7, KLF3) mean "not found in DGIdb / no records", the expected answer for TFs, not evidence of undruggability. THRB's 28 approved drugs are almost all agonists, which do not match a predicted knockout; no approved inhibitory record exists. KLF12 (gimeracil, sorafenib) and MAFK (rifampin) records have no stated direction and are probably not selective inhibitors.

**Stress-gene flag:** none of the 5 shortlisted TFs is flagged. Flagged hubs (8, none shortlisted):
- heart pericytes FOSL2: p all/healthy 0.212/0.222, rank 7, not shortlisted
- heart smooth muscle cells JUNB: p all/healthy 0.129/0.248, rank 8, not shortlisted
- heart pericytes FOS: p all/healthy 0.040/0.394, rank 14, not shortlisted
- heart pericytes NFIL3: p all/healthy 0.424/0.535, rank 23, not shortlisted
- heart pericytes JUNB: p all/healthy 0.758/0.434, rank 27, not shortlisted
- heart smooth muscle cells ATF3: p all/healthy 0.733/0.762, rank 29, not shortlisted
- heart fibroblasts FOS: p all/healthy 0.010/0.881, rank 34, not shortlisted
- heart fibroblasts EGR1: p all/healthy 0.257/0.970, rank 40, not shortlisted
FOS in fibroblasts (p 0.010 all donors) and pericytes (p 0.040) look like hits in the all-donor score only; both fail the healthy-only score, and FOS is an immediate-early dissociation-stress gene, so an age signal there may be a handling artifact. They were left out by the rule, not dropped silently. Note KLF3/7/12 are not in the flagged list (only KLF2/4/6); whether they respond to handling is not checked.

**Limitations carried over:** only heart (12 donors after excluding Sample_1941; 4 young / 8 old, 3+3 healthy; SMC-specific counts may be smaller, scGPT used 4/4 in SMC); weak age signals; nominal hubs (no regulon BH-significant at the GRN stage); hubs selected on age-associated activity so beating random TFs is partly selection; null TFs not matched on expression/out-degree; healthy-only score uses the network fitted on all donors; generic hg19 promoter base GRN, linear model, no feedback or protein effects; KO/OE are mirror images; SMC pseudotime root is unstable; no result survives BH. scGPT is zero-shot, embedding space, and may not beat simple baselines. All outputs are computational hypotheses, not evidence of rejuvenation.
**Plan caveats:** clocks (Horvath/PhenoAge/GrimAge, transcriptomic clocks) could not be confirmed as validated in cultured vascular SMC. Delivery and feasibility statements are my own reasoning. The predicted gene-effects file holds the old-cell shift, not a young-minus-old column.
**Outputs:** candidate_table.csv, candidate_genes.txt, dgidb_summary.csv, dgidb_interactions.csv, dgidb_gene_categories.csv, fig9_funnel.png, validation_plan.md, this log.
