# Validation stage decision log (Step 5)

**Everything here is an untested computational hypothesis. No candidate is validated, significant after correction, or a drug target.**

## Inputs
- Perturbation run used: `analysis_results/perturbation_20261207_165643` (newest folder with `perturbation_summary.csv`; `perturbation_20261207_145500` has none). Read-only; nothing was written there. Its decision log was read first.
- Output folder: `analysis_results/validation_20261207_192756`. No processed `.h5ad` files, CellOracle, SCENIC, Palantir or scores were touched or recomputed.

## Prioritization
- Script: `src/07_validation/prioritize_candidates.py`, default thresholds unchanged: alpha 0.05, near-miss 0.10, BH q < 0.05 for `passes_bh`.
- 27 hub candidates in the table (26 simulated; cardiomyocyte ZNF407 was not in the base GRN and is not in the table). Pre-specified mode only, each TF once per cell type.
- Shortlist: **6** (rule: empirical p < 0.05 in both all-donor and healthy-only = `beats_null_both`, 4 rows; or both p < 0.10 = `near_miss`, 2 rows). Unique genes: BACH2, FOSL2, FOXN3, FOXO1, FOXO3 (5).
- **Passing BH (q < 0.05) in both scorings: 0.** Best q: 0.064 healthy-only, 0.129 all-donor.

| rank | cell type | TF | mode | all-donor cos / p / q | healthy cos / p / q | tier | stress gene |
|---|---|---|---|---|---|---|---|
| 1 | fibroblasts | BACH2 | knockout | 0.262 / 0.010 / 0.129 | 0.408 / 0.010 / 0.064 | beats null both | no |
| 2 | endothelial cells | FOSL2 | knockout | 0.318 / 0.040 / 0.129 | 0.425 / 0.030 / 0.129 | beats null both | yes |
| 3 | fibroblasts | FOSL2 | knockout | 0.126 / 0.040 / 0.129 | 0.420 / 0.010 / 0.064 | beats null both | yes |
| 4 | fibroblasts | FOXN3 | knockout | 0.130 / 0.040 / 0.129 | 0.393 / 0.010 / 0.064 | beats null both | no |
| 5 | endothelial cells | FOXO1 | knockout | 0.341 / 0.040 / 0.129 | 0.293 / 0.059 / 0.221 | near miss | no |
| 6 | fibroblasts | FOXO3 | knockout | 0.110 / 0.069 / 0.180 | 0.316 / 0.020 / 0.103 | near miss | no |

## Stress-gene flags
- Shortlisted with flag: endothelial cells FOSL2 (rank 2) and fibroblasts FOSL2 (rank 3). Both are discussed in `validation_plan.md`; neither was dropped. FOSL2 also gave near-null scores in cardiomyocytes (cosine about -0.03), so it is inconsistent across cell types.
- Flagged but not shortlisted: endocardial cells KLF2 (rank 8), fibroblasts NFIL3 (rank 9), pericytes JUNB (rank 10), pericytes FOSL2 (rank 12), cardiomyocytes FOSL2 (rank 17), pericytes NFIL3 (rank 21), endocardial cells EGR1 (rank 24).

## DGIdb
- Endpoint: `https://dgidb.org/api/graphql`. Query date: 2026-12-07 (live query succeeded). Script `src/07_validation/query_dgidb.py`. Raw responses cached at `analysis_results/validation_cache/dgidb_cache.json` (5 genes); re-run offline from the cache, `--refresh` only to re-query.
- Outputs: `dgidb_summary.csv`, `dgidb_interactions.csv`, `dgidb_gene_categories.csv`.

| gene | interactions | approved drugs | approved drug names |
|---|---|---|---|
| BACH2 | 1 | 1 | OCTENIDINE |
| FOSL2 | 0 | 0 | none |
| FOXN3 | 0 | 0 | none |
| FOXO1 | 5 | 3 | CYCLOPHOSPHAMIDE ANHYDROUS;EPIRUBICIN;FLUOROURACIL |
| FOXO3 | 20 | 7 | MERCAPTOPURINE;MOZAVAPTAN;PODOFILOX;RESVERATROL;TILMICOSIN;VINBLASTINE;VINCRISTINE |

- No interaction in `dgidb_interactions.csv` has a stated directionality (all NaN), so no drug can be matched to loss-of-function. Records are mostly PRISM screen or ClinPGx pharmacogenomic entries, not evidence of a drug acting on the TF. FOSL2 and FOXN3 returned 0 interactions; this is the expected result for a TF and does not mean they are undruggable in principle. For them the proposal relies on CRISPRi/RNAi (own reasoning on feasibility).

## Limitations carried over from the perturbation stage
- Few donors: 5 young vs 7 old; healthy-only 3 vs 3. Age is confounded with disease.
- Weak age signals (one regulon passed FDR in the GRN stage); nothing passes BH.
- Hubs were chosen for age-associated activity and their targets added to the gene space, so beating random TFs is partly selection; null TFs are not matched on expression or out-degree.
- Generic hg19 promoter base GRN, not tissue-specific, no matched ATAC-seq.
- All-donor and healthy-only scores share one network fitted on all donors: consistency, not replication.
- KO and OE are mirror images (correlation -0.95 to -1.00): one piece of evidence; only the pre-specified mode is used.
- FOSL2/NFIL3-type regulons contain immediate-early genes that may reflect tissue handling.
- Scores are exploratory direction metrics from a linear simulation, not tests or experimental evidence.

## Other notes from this stage (own reasoning)
- FOXO1 and FOXO3 knockout is predicted to move old cells toward young, which is biologically unexpected given their usual pro-longevity role; I treat it as a possible model artifact.
- Several top predicted shifts in fibroblast/endothelial runs are cardiomyocyte genes (MYH7, TTN, MB), probably ambient RNA; these are not usable readouts in culture.
- Clock validity in cardiac fibroblasts and cardiac microvascular endothelial cells could not be confirmed here; a reviewer must check the literature.
- A person must review the plan before any lab work.
