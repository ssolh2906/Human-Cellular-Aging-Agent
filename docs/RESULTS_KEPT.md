# Results kept on GitHub

Only one pipeline run is tracked in this repository: the **final heart-only run, `20261211_084736`**.
It is the run every figure and number in the CS223 project report comes from.
All other runs were untracked with `git rm --cached`; they remain on local disk and in git history.

## Kept folders

| Stage | Folder (`analysis_results/`) | Files |
|---|---|---|
| QC and normalization | `qc_20261211_084749` | 4 |
| Clustering and young/old grouping | `bubbletree_20261211_085325` | 3 |
| Cell types and young vs old DE | `de_markers_20261211_085439` | 29 |
| Gene regulatory networks (SCENIC) | `grn_20261211_085941` | 15 |
| Pseudotime (Palantir) | `pseudotime_20261211_232334` | 19 |
| In silico perturbation (CellOracle) | `perturbation_20261211_233155` | 55 |
| In silico perturbation (scGPT) | `scgpt_20261212_000405` | 44 |
| Candidate prioritization | `validation_20261212_002816` | 8 |
| Assembled run report | `report_20261211_084736_heartonly` | 40 |
| DGIdb query cache (shared) | `validation_cache` | 1 |
| | **total** | **218** (plus `analysis_results/.gitkeep`) |

## What each folder holds

- **`qc_20261211_084749`** — decision log (`qc_decision_log.md`); 2 CSV result table(s); 1 figure(s).
- **`bubbletree_20261211_085325`** — decision log (`bubbletree_decision_log.md`); 1 CSV result table(s); 1 figure(s).
- **`de_markers_20261211_085439`** — decision log (`de_markers_decision_log.md`); 3 CSV result table(s); 25 figure(s).
- **`grn_20261211_085941`** — decision log (`grn_decision_log.md`); 12 CSV result table(s); 1 figure(s); other: `driver.sh`.
- **`pseudotime_20261211_232334`** — decision log (`pseudotime_decision_log.md`); 15 CSV result table(s); 2 figure(s); other: `excluded_samples.txt`.
- **`perturbation_20261211_233155`** — decision log (`perturbation_decision_log.md`); 36 CSV result table(s); 17 figure(s); other: `driver_status.txt`.
- **`scgpt_20261212_000405`** — decision log (`scgpt_decision_log.md`); 42 CSV result table(s); 1 figure(s).
- **`validation_20261212_002816`** — decision log (`validation_decision_log.md`); 4 CSV result table(s); 1 figure(s); other: `candidate_genes.txt`, `validation_plan.md`.
- **`report_20261211_084736_heartonly`** — 38 figure(s); other: `report.md`, `validation_plan.md`.
- **`validation_cache`** — other: `dgidb_cache.json`.

## Removed from GitHub (kept locally)

1254 files across 70 folders were untracked. They are earlier or alternative runs:

<details><summary>Folder list</summary>

- `analysis_results/age9_leaveout_1941_20261207`
- `analysis_results/bubbletree_20261203_112745`
- `analysis_results/bubbletree_20261206_162350`
- `analysis_results/bubbletree_20261209_022252`
- `analysis_results/bubbletree_20261210_053010`
- `analysis_results/bubbletree_20261211_005533`
- `analysis_results/bubbletree_20261211_071828`
- `analysis_results/bubbletree_20261212_003719`
- `analysis_results/de_markers_20261130_125238`
- `analysis_results/de_markers_20261206_162541`
- `analysis_results/de_markers_20261209_022513`
- `analysis_results/de_markers_20261210_053159`
- `analysis_results/de_markers_20261211_005715`
- `analysis_results/de_markers_20261211_071939`
- `analysis_results/de_markers_20261212_003854`
- `analysis_results/grn_20261130_150707`
- `analysis_results/grn_20261130_160813`
- `analysis_results/grn_20261206_163454`
- `analysis_results/grn_20261209_022950`
- `analysis_results/grn_20261210_053940`
- `analysis_results/grn_20261211_011432`
- `analysis_results/grn_20261211_072447`
- `analysis_results/grn_20261212_004623`
- `analysis_results/perturbation_20261207_145500`
- `analysis_results/perturbation_20261207_165643`
- `analysis_results/perturbation_20261209_055540`
- `analysis_results/perturbation_20261210_065524`
- `analysis_results/perturbation_20261211_023734`
- `analysis_results/perturbation_20261211_082549`
- `analysis_results/perturbation_20261211_103114`
- `analysis_results/perturbation_20261212_015939`
- `analysis_results/pseudotime_20261209_054555`
- `analysis_results/pseudotime_20261210_064852`
- `analysis_results/pseudotime_20261211_022355`
- `analysis_results/pseudotime_20261211_081732`
- `analysis_results/pseudotime_20261211_102340`
- `analysis_results/pseudotime_20261212_014947`
- `analysis_results/pseudotime_age_anchored_1941_excluded_20261207`
- `analysis_results/pseudotime_blindtest_20261207_113513`
- `analysis_results/qc_20261203_111400`
- `analysis_results/qc_20261206_161653`
- `analysis_results/qc_20261209_021504`
- `analysis_results/qc_20261210_052247`
- `analysis_results/qc_20261211_004818`
- `analysis_results/qc_20261211_071323`
- `analysis_results/qc_20261212_003019`
- `analysis_results/report_20261209_021453`
- `analysis_results/report_20261210_052228`
- `analysis_results/report_20261211_004759`
- `analysis_results/report_20261211_071309`
- `analysis_results/report_20261212_003004_heart_brain`
- `analysis_results/scgpt_20261210_072842`
- `analysis_results/scgpt_20261211_030709`
- `analysis_results/scgpt_20261211_084103`
- `analysis_results/scgpt_20261211_105919`
- `analysis_results/scgpt_20261211_142522`
- `analysis_results/scgpt_20261211_145134`
- `analysis_results/scgpt_20261211_150758`
- `analysis_results/scgpt_20261211_175420`
- `analysis_results/scgpt_20261212_021710`
- `analysis_results/validation_20261207_192756`
- `analysis_results/validation_20261209_062818`
- `analysis_results/validation_20261210_074912`
- `analysis_results/validation_20261211_071129`
- `analysis_results/validation_20261211_084541`
- `analysis_results/validation_20261211_144939`
- `analysis_results/validation_20261211_150608`
- `analysis_results/validation_20261211_151233`
- `analysis_results/validation_20261211_180319`
- `analysis_results/validation_20261212_023045`

</details>

Notably this includes the **heart+brain run `20261212_003004`** and every exploratory run from 3–11 December.
The heart+brain run is the one the report's brain appendix refers to; keep a local copy if those numbers are still needed.

## Notes

- Files were untracked, not deleted. `git log -- <path>` still shows them, and `git checkout <old-commit> -- <path>` restores one.
- `.gitignore` now ignores `analysis_results/*` and re-includes only the folders listed above, so a new run will not be committed by accident.
- Large per-run tables (`de_*.csv`, `grn_adjacencies_*.csv`, `perturbation_gene_effects_*.csv`) were already ignored before this change and are local-only even for the kept run.
