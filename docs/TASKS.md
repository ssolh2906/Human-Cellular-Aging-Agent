# Human Cellular Aging Agent — Task Overview

## Background

Cells age by losing epigenetic marks, degrading function and regenerative capacity. The goal of this project is to find **transcription factors (TFs)** that can partially reprogram old cells back to a youthful state — without erasing cell identity or causing tumor risk.

Key concepts:
- **Partial epigenetic reprogramming**: reset the epigenome using TF combinations
- **AI discovery engine**: use in-silico experiments to narrow the massive TF search space
- **LNP-mRNA delivery**: temporarily express rejuvenating TFs via lipid nanoparticles

---

## Objective

Build a computational pipeline using **scRNA-seq data** to:
1. Characterize aging at the single-cell level
2. Infer which transcription factors regulate aging genes
3. Simulate which TF perturbations reverse the aging signature

---

## Pipeline Steps

### Step 1 — Define the Aging Transcriptomic Signature

**Goal:** Establish what "young" vs "old" looks like at single-cell resolution.

**Data setup:**
- Download datasets from the "Cell Aging" Google Drive folder
- Each `Sample_<#>.tar` unpacks to 3 files: `_matrix.mtx`, `_feature.tsv`, `_barcodes.tsv`
- `metadata.json` gives each sample's numeric age (plus tissue, sex, disease status); there is no young/old label, so the agent defines the grouping
- Convert all `.mtx`/`.tsv` trios to `.h5ad` with the `preprocess` stage (`src/01_preprocess/convert_to_h5ad.py`, plain script, no agent)
- Raw `.tar` files and `metadata.json` go in `./data/broad/`; `.h5ad` files are saved to `./data/converted_h5ad_data/Sample_<id>.h5ad`

**Analysis (AI agent, Claude Sonnet 5.5 — `claude-sonnet-5-5`):**
- Everything after the h5ad conversion runs through the ReAct agent in `src/agent/`
- The agent works autonomously: it opens the data, looks at the numbers and plots, picks parameters (QC thresholds, young/old grouping, clustering resolution, ...), tries alternatives, and re-runs when a result looks wrong
- Read each `.h5ad` and run standard scRNA-seq pipeline: QC → normalization → clustering
- Save processed outputs to `./output/` with a modified filename

**scBubbleTree** (pure-Python reimplementation based on the course examples, not the R package):
- Build a scBubbleTree for each processed `.h5ad` output
- Use trees to:
  - **Differential Expression (DE):** compare young vs old within the same cell type
  - **Age-associated markers:** identify up-regulated genes (senescence, inflammation, dysfunction) and down-regulated genes (metabolism, proteostasis)

Stages for this step (`python src/agent/run.py --stage <name>`; `--stage all` runs them in this order):
- `download`, `preprocess` (plain scripts): Google Drive → `data/broad/` → `data/converted_h5ad_data/`
- `qc`: QC metrics → filtering → normalization → PCA, one processed `.h5ad` per sample (prompt from Heather's `02_scRNA_analysis` script)
- `bubbletree`: Leiden clustering → young/old grouping → one saved tree per sample
- `de_markers`: cell-type labels for bubbles, young vs old DE within each cell type, age-associated marker lists

**Report** (written by the agent to `./analysis_results/`), two tabs:
- **Final results:** the pipeline run with the final chosen parameters, from intermediate outputs to final results
- **Agent decision log:** what was run with which numbers, and why something was re-run (very short, in English)

---

### Step 2 — Infer Gene Regulatory Networks (GRNs)

**Goal:** Map which TFs control age-associated genes.

- **SCENIC**: infer active TFs and their target gene sets (regulons)
- **Network topology**: identify "hub" TFs that regulate large modules of aging genes

---

### Step 3 — Model Cellular Trajectories & Pseudotime

**Goal:** Treat aging as a continuous process, not a binary state.

- **Pseudotime analysis** (Monocle3 or Palantir): order cells along a young → old trajectory
- **Reprogramming trajectories**: if Yamanaka factor data is available, map which proteins drive cells backward along the aging axis

---

### Step 4 — In Silico Perturbation Screening

**Goal:** Computationally predict which TF perturbations reverse aging.

- **CellOracle**: simulate knockout and moderate over-expression of GRN hub TFs with a human promoter base network. The current runner uses age-group-specific links and scores donor-equal-weighted predicted old-cell shifts against all-donor and healthy-donor young-minus-old expression signatures. The healthy-only score uses shifts from healthy old donors, but its fitted network still includes all donors. Scores are exploratory direction metrics, not significance tests or experimental evidence.
- **Foundation models**: scGPT and GEARS are not part of the current implemented perturbation stage.

---

### Step 5 — Prioritize and Validate Candidates

**Goal:** Filter computational hits to a shortlist for wet-lab follow-up.

- **Candidate prioritization**: `src/07_validation/prioritize_candidates.py` reads a perturbation run's `perturbation_summary.csv` (read-only) and writes a ranked `candidate_table.csv`: pre-specified mode only, each TF counted once, with the all-donor and healthy-only cosine, empirical p and BH q, a `beats_null_both` flag, a `near_miss` flag, and a `stress_gene` flag for immediate-early / dissociation-stress TFs (FOS/FOSL/JUN/EGR/ATF/NR4A/KLF2/4/6/IER2/NFIL3). Nothing in the current run passes BH correction, so every candidate is exploratory.
- **Druggability check**: `src/07_validation/query_dgidb.py` queries DGIdb's GraphQL API (`https://dgidb.org/api/graphql`) for the shortlist and caches the raw responses in `analysis_results/validation_cache/dgidb_cache.json`, so a re-run needs no internet. Most TFs have no direct small-molecule drug; an empty result is the expected answer for a TF, not a failed query.
- **Experimental validation plan**: the agent writes `validation_plan.md`, one section per shortlisted candidate: CRISPRi/RNAi for a predicted knockout or CRISPRa/mRNA for a predicted over-expression, a matched aged primary cell model, and readouts (transcriptomic and epigenetic aging clocks, senescence markers, recovery of the predicted gene shift). It is a proposal for laboratory work and is labelled as untested; this stage runs no experiment.

---

## Decisions

- **2026-11-30 — Solhee: Heart only from DE onward.** Brain samples are left out of DE and the later steps. Why: in brain, 3 of the 4 young donors have MS and only one healthy young donor exists, so age cannot be separated from disease. Heart has a clean healthy contrast (39/40/44 vs 68/71/75).
- **2026-12-10 — Solhee: Tissue scope is a run option, not a prompt rule.** `run.py --tissue` (default: all tissues; an unmatched value also means all) replaces the "Heart only" lines in the stage prompts, and every agent stage gets the scope as a "Run scope" block. Tissues are always analysed separately. The heart-only analysis above is now `--tissue heart`; the reason to prefer it (brain's MS confound) still holds.

---

## Key Tools

| Task | Tool |
|---|---|
| scRNA-seq analysis | Scanpy / Claude Sonnet 5.5 agent |
| Visualization | scBubbleTree |
| GRN inference | SCENIC |
| Pseudotime | Monocle3 / Palantir |
| Network perturbation | CellOracle |
| DL perturbation prediction | scGPT / GEARS |
| Druggability lookup | DGIdb |

---

## File Conventions

| Path | Contents |
|---|---|
| `data/broad/` | Raw `Sample_<id>.tar(.gz)`, `metadata.json`, `gene_map.tsv` |
| `data/converted_h5ad_data/` | Input `.h5ad` files (converted from raw `.mtx`/`.tsv`) |
| `output/` | Step 1 outputs. Processed `.h5ad` files after QC + normalization go to `output/processed_h5ad/Sample_<id>_processed.h5ad` (written by the `qc` stage; `bubbletree` adds clusters and age groups) |
| `analysis/` | Saved scBubbleTrees, one folder per run: `analysis/bubbletree_<YYYYMMDD_HHMMSS>/` |
| `analysis_results/` | Agent-written reports and decision logs, figures, candidate lists |
| `logs/` | Full agent run logs (gitignored) |
| `src/00_download/` | Download the raw `Sample_<#>.tar` files |
| `src/01_preprocess/` | `preprocess` stage: `.mtx`/`.tsv` → `.h5ad` conversion; gene symbol map |
| `src/02_scRNA_analysis/` | Final scripts of the `qc` stage (`pipeline/`): QC → filtering → normalization → PCA (Step 1) |
| `src/03_bubbletree/` | scBubbleTree (`bubbletree.py`): tree construction, A*, cross-tree search |
| `src/04_grn/` | SCENIC GRN inference (Step 2) |
| `src/05_pseudotime/` | Age-anchored Palantir trajectory analysis (Step 3) |
| `src/06_perturbation/` | CellOracle perturbation runner (Step 4) |
| `src/07_validation/` | Candidate prioritization, DGIdb druggability lookup and the proposed validation plan (Step 5) |
| `src/agent/` | Shared ReAct agent; one stage prompt per task in `src/agent/prompts/` |
| `notebooks/` | Exploratory Jupyter notebooks |

Folder numbers do not follow the Step numbers: pseudotime (Step 3) is `05`, perturbation (Step 4) is `06`.

Every source file starts with its author's initials on the first line (e.g. `#ST`, `# HH`).
