# PROPOSED laboratory validation plan (untested; for human review)

**Status: proposal only.** Nothing here has been run in a lab. No candidate is validated, rejuvenating or a drug target. This stage filtered existing results, looked up DGIdb, and wrote this plan; a person must review and run it.

## Shared preamble

- **Source.** CellOracle run `analysis_results/perturbation_20261211_023734` (its decision log was read first), plus scGPT run `analysis_results/scgpt_20261211_145134` as a second model view. Pipeline run 20261211_004759.
- **What the scores are.** Exploratory direction-of-change cosines from one linear simulation on a generic hg19 promoter base GRN (not cell-type specific, no ATAC). Empirical p is relative to ~100 random TFs in the same model. Each TF is counted once per cell type, in its pre-specified mode (here: knockout, because activity rises with age). KO and OE are mirror images (effect correlation about -0.997 to -0.999), so they are not two pieces of support.
- **Donors.** Heart only: 12 donors after excluding Sample_1941 (age 9), ages 27-75; 4 young (<53) / 8 old, with 3 healthy young / 3 healthy old. Brain was not simulated (only 1 healthy young donor), so there are no brain candidates. Tissues were never pooled.
- **Not independent.** The all-donor and healthy-only scores come from one network fitted on all donors, so agreement between them is consistency, not replication. Hubs were chosen for age-associated activity and their targets were added to the gene space, so beating random TFs is partly selection. Null TFs were not matched on expression or out-degree.
- **Multiple testing.** No candidate passes BH (best q = 0.138 all-donor, 0.203 healthy-only, across all hubs). The five shortlisted candidates are hypotheses, not corrected results.
- **scGPT.** Zero-shot, embedding-space, same hubs/donors/selection; consistency, not replication. It agrees (both p<0.10) with 2 of 5 shortlisted candidates (KLF7, THRB).
- **Stress genes.** None of the five shortlisted TFs is flagged as an immediate-early/dissociation-stress gene (see the decision log for flagged hubs that were not shortlisted).
- **DGIdb.** Queried at https://dgidb.org/api/graphql (responses cached in `analysis_results/validation_cache/dgidb_cache.json`). TFs rarely have direct drugs; an empty result is expected and says nothing about druggability in principle. Anything about delivery or feasibility below that is not a DGIdb record is **my own reasoning** and should be checked.
- **Cell model for all five.** All five are in *heart smooth muscle cells*, fitted on heart tissue from this project's donors (ages 27-75). Proposed model: primary human coronary artery (or aortic) vascular smooth muscle cells, ideally from donors >=60 y with a young (<=40 y) donor comparator, low passage (P3-P6, record population doublings). *Own reasoning:* vendor cells often come from few, poorly aged donors, and culture itself drives senescence, so donor age and passage must be recorded and matched. The tissue SMC population may include pericyte-like or vascular and non-vascular heart SMC; the match to cultured coronary SMC is an assumption.
- **Readouts proposed for all five** (run in the same experiment, >=3 independent donors/lines, >=3 replicates):
  - Epigenetic clock: Horvath pan-tissue clock and/or DNAm PhenoAge/GrimAge from EPIC arrays. I could not confirm that any of these is validated in cultured vascular SMC specifically; the Horvath clock is reported (from my recollection, unverified here) to track population doublings in culture, so passage must be matched across arms.
  - Transcriptomic clock: e.g. a published multi-tissue or tissue-agnostic transcriptomic age model applied to bulk RNA-seq. I could not confirm validation in cultured SMC; treat as exploratory, and also report the simple project-specific check below.
  - Senescence: CDKN1A, CDKN2A (RT-qPCR), SA-beta-gal, SASP (IL6, IL1B, CXCL8, MMP3), plus proliferation (EdU/Ki-67).
  - Predicted gene shift: bulk RNA-seq of perturbed vs control cells, compared with the predicted shift in `perturbation_gene_effects_heart_smooth_muscle_cells.csv` (column `mean_shift_old`, knockout, both signature sets). Report the sign agreement and correlation of the top-shifted genes. Note: this file stores the predicted shift of old cells, not a young-minus-old column.
- **Controls for all five.** Non-targeting guide (CRISPRi) or scrambled siRNA; a dead-dCas9/empty-vector arm for CRISPRi; an unrelated expressed TF knocked down as a specificity control; confirm knockdown by RT-qPCR/western. A literature TF positive control (own suggestion): a well-studied senescence regulator in vascular SMC such as TP53 or CDKN2A knockdown, so the assay can show a direction at all.
- **Expected effect size (own reasoning).** The computational signal is weak (cosines 0.39-0.60) and the predicted per-gene shifts are small (see each section), so a measurable change may require many replicates; a null result is plausible and informative.

---

## 1. heart smooth muscle cells x KLF7  (UNTESTED proposal)

**Computational evidence (exploratory).**
- Pre-specified mode: knockout (activity up with age); lab direction: loss_of_function. Counted once; OE is the mirror image and is not extra support.
- CellOracle cosine all donors / healthy-only: 0.603 / 0.656.
- Empirical p all / healthy: 0.010 / 0.010 (null percentile 100 / 100).
- BH q (across all hubs) all / healthy: 0.138 / 0.203 -> **does not pass BH**. Both scores come from one network, so this is consistency, not replication.
- Stress-gene flag: no.
- scGPT cosine all/healthy 0.493 / 0.431; p 0.010 / 0.010; agrees (both p<0.10). Strongest candidate on every score here: top of the null in both scorings and scGPT agrees. Still not BH-significant.

**Perturbation to run (loss of function).** CRISPRi (dCas9-KRAB, 2-3 guides) or siRNA pool against KLF7, versus non-targeting guide / scrambled siRNA. DGIdb: No DGIdb record (gene not found in DGIdb; 0 interactions, 0 approved drugs). No direct drug. Feasibility route: CRISPRi (dCas9-KRAB) or siRNA against KLF7 are the feasible options (own reasoning); lentiviral/AAV delivery of dCas9-KRAB + guides, or lipid-nanoparticle siRNA, in primary SMC.

**Cell model.** Primary aged human coronary artery smooth muscle cells, low passage (see preamble). Simulation was fitted on heart tissue SMC from this project's heart donors (27-75 y), not on cultured cells.

**Readouts.** Epigenetic clock and transcriptomic clock (neither confirmed as validated in cultured SMC), CDKN1A/CDKN2A, SA-beta-gal, SASP cytokines, and whether the predicted shift is recovered: KLF7 itself (-0.25), RYR2, SORBS1, SORBS2, PDLIM5, MBNL1, KCNMA1, COL4A1 all predicted to drop; DLC1 to rise (all small, |shift| <= 0.17). Several of these are cardiac/contractile genes, which for SMC may reflect ambient or mixed-cell signal; check this.

**Feasibility note.** Delivery into primary SMC by lentivirus (CRISPRi) or lipid/electroporated siRNA is routine for cultured cells but I have not checked efficiency for these cells (own reasoning). The computational signal is weak, so expect a small effect. *Worth pursuing* if knockdown is confirmed and, across >=3 donors, clock/senescence readouts move toward the young state beyond the non-targeting control and the predicted gene shifts show matching sign. *Drop* if knockdown works but no readout moves, or if changes follow the control TF or passage/proliferation differences.

---

## 2. heart smooth muscle cells x THRB  (UNTESTED proposal)

**Computational evidence (exploratory).**
- Pre-specified mode: knockout (activity up with age); lab direction: loss_of_function. Counted once; OE is the mirror image and is not extra support.
- CellOracle cosine all donors / healthy-only: 0.528 / 0.577.
- Empirical p all / healthy: 0.020 / 0.020 (null percentile 99 / 99).
- BH q (across all hubs) all / healthy: 0.138 / 0.203 -> **does not pass BH**. Both scores come from one network, so this is consistency, not replication.
- Stress-gene flag: no.
- scGPT cosine all/healthy 0.359 / 0.321; p 0.050 / 0.030; agrees (both p<0.10). Passes the null in both scorings (healthy-only direction also holds) and scGPT agrees (p 0.050/0.030). Not BH-significant.

**Perturbation to run (loss of function).** CRISPRi (dCas9-KRAB, 2-3 guides) or siRNA pool against THRB, versus non-targeting guide / scrambled siRNA. DGIdb: 109 DGIdb interactions, 28 with an approved drug. But almost all directional records are *agonists* (ACTIVATING: resmetirom, tiratricol, levothyroxine, liothyronine, dextrothyroxine and others); the only INHIBITORY record is NH-3, which is not approved. So **no approved drug in DGIdb matches the predicted loss-of-function direction.** Many other 'approved' records (doxorubicin, daunorubicin, dactinomycin, methylene blue, spironolactone, etc.) have no stated direction and are likely non-selective; they should not be read as THRB inhibitors. Feasibility route: CRISPRi/siRNA against THRB; or, as a purely pharmacological side test, withdraw thyroid hormone (T3/T4 in serum; use charcoal-stripped serum) and compare to adding T3 (own reasoning). THRA may compensate, so measure both. Caution: systemic thyroid hormone has major cardiac effects, so a drug-based approach is not a clean test of the SMC prediction.

**Cell model.** Primary aged human coronary artery smooth muscle cells, low passage (see preamble). Simulation was fitted on heart tissue SMC from this project's heart donors (27-75 y), not on cultured cells.

**Readouts.** Epigenetic clock and transcriptomic clock (neither confirmed as validated in cultured SMC), CDKN1A/CDKN2A, SA-beta-gal, SASP cytokines, and whether the predicted shift is recovered: THRB itself (-0.27), TPM2, SORBS2, MTHFD1L, CNTN4, DMD, LPP, SYNPO2, NAV2 predicted to drop; DLC1 to rise (|shift| <= 0.19).

**Feasibility note.** Delivery into primary SMC by lentivirus (CRISPRi) or lipid/electroporated siRNA is routine for cultured cells but I have not checked efficiency for these cells (own reasoning). The computational signal is weak, so expect a small effect. *Worth pursuing* if knockdown is confirmed and, across >=3 donors, clock/senescence readouts move toward the young state beyond the non-targeting control and the predicted gene shifts show matching sign. *Drop* if knockdown works but no readout moves, or if changes follow the control TF or passage/proliferation differences.

---

## 3. heart smooth muscle cells x KLF12  (UNTESTED proposal)

**Computational evidence (exploratory).**
- Pre-specified mode: knockout (activity up with age); lab direction: loss_of_function. Counted once; OE is the mirror image and is not extra support.
- CellOracle cosine all donors / healthy-only: 0.458 / 0.488.
- Empirical p all / healthy: 0.020 / 0.020 (null percentile 99 / 99).
- BH q (across all hubs) all / healthy: 0.138 / 0.203 -> **does not pass BH**. Both scores come from one network, so this is consistency, not replication.
- Stress-gene flag: no.
- scGPT cosine all/healthy -0.028 / -0.081; p 0.465 / 0.576; does NOT agree. Beats the null in CellOracle but scGPT does not agree (p 0.47/0.58, cosine about -0.03/-0.08): treat as lower confidence than KLF7 and THRB.

**Perturbation to run (loss of function).** CRISPRi (dCas9-KRAB, 2-3 guides) or siRNA pool against KLF12, versus non-targeting guide / scrambled siRNA. DGIdb: 2 DGIdb interactions, both approved drugs (gimeracil, sorafenib), both from PRISM with no interaction type or direction recorded. They are unlikely to be selective KLF12 inhibitors; no directionality matches knockout. KLF12 is categorised as a transcription factor only. Feasibility route: CRISPRi or siRNA against KLF12 (own reasoning). No small-molecule route is supported by the records.

**Cell model.** Primary aged human coronary artery smooth muscle cells, low passage (see preamble). Simulation was fitted on heart tissue SMC from this project's heart donors (27-75 y), not on cultured cells.

**Readouts.** Epigenetic clock and transcriptomic clock (neither confirmed as validated in cultured SMC), CDKN1A/CDKN2A, SA-beta-gal, SASP cytokines, and whether the predicted shift is recovered: KLF12 itself (-0.61), RGS6, ZBTB16, DMD, PRKG1, ZFPM2, SDK1, DTNA, LPP, NFIA predicted to drop (|shift| <= 0.37), the largest predicted shifts of the five.

**Feasibility note.** Delivery into primary SMC by lentivirus (CRISPRi) or lipid/electroporated siRNA is routine for cultured cells but I have not checked efficiency for these cells (own reasoning). The computational signal is weak, so expect a small effect. *Worth pursuing* if knockdown is confirmed and, across >=3 donors, clock/senescence readouts move toward the young state beyond the non-targeting control and the predicted gene shifts show matching sign. *Drop* if knockdown works but no readout moves, or if changes follow the control TF or passage/proliferation differences.

---

## 4. heart smooth muscle cells x MAFK  (UNTESTED proposal)

**Computational evidence (exploratory).**
- Pre-specified mode: knockout (activity up with age); lab direction: loss_of_function. Counted once; OE is the mirror image and is not extra support.
- CellOracle cosine all donors / healthy-only: 0.434 / 0.469.
- Empirical p all / healthy: 0.020 / 0.020 (null percentile 99 / 99).
- BH q (across all hubs) all / healthy: 0.138 / 0.203 -> **does not pass BH**. Both scores come from one network, so this is consistency, not replication.
- Stress-gene flag: no.
- scGPT cosine all/healthy 0.083 / 0.017; p 0.267 / 0.374; does NOT agree. Beats the null in CellOracle but scGPT does not agree (p 0.27/0.37). Very small predicted gene shifts; lowest priority for bench time.

**Perturbation to run (loss of function).** CRISPRi (dCas9-KRAB, 2-3 guides) or siRNA pool against MAFK, versus non-targeting guide / scrambled siRNA. DGIdb: 1 DGIdb interaction, 1 approved drug (rifampin; ClinPGx, 1 publication, no direction recorded). Likely a pharmacogenomic annotation, not a MAFK inhibitor. Also categorised enzyme/transcription factor. Feasibility route: CRISPRi or siRNA against MAFK (own reasoning). MAFK is a small bZIP partner of NRF2/BACH factors, so partial redundancy with MAFF/MAFG is likely; consider combined knockdown.

**Cell model.** Primary aged human coronary artery smooth muscle cells, low passage (see preamble). Simulation was fitted on heart tissue SMC from this project's heart donors (27-75 y), not on cultured cells.

**Readouts.** Epigenetic clock and transcriptomic clock (neither confirmed as validated in cultured SMC), CDKN1A/CDKN2A, SA-beta-gal, SASP cytokines, and whether the predicted shift is recovered: MAFK itself (-0.07), ACTA2, COL4A1, RYR2, PCDH7, TPM2 predicted to shift by only ~0.01-0.02, i.e. a very small predicted effect.

**Feasibility note.** Delivery into primary SMC by lentivirus (CRISPRi) or lipid/electroporated siRNA is routine for cultured cells but I have not checked efficiency for these cells (own reasoning). The computational signal is weak, so expect a small effect. *Worth pursuing* if knockdown is confirmed and, across >=3 donors, clock/senescence readouts move toward the young state beyond the non-targeting control and the predicted gene shifts show matching sign. *Drop* if knockdown works but no readout moves, or if changes follow the control TF or passage/proliferation differences.

---

## 5. heart smooth muscle cells x KLF3  (UNTESTED proposal)

**Computational evidence (exploratory).**
- Pre-specified mode: knockout (activity up with age); lab direction: loss_of_function. Counted once; OE is the mirror image and is not extra support.
- CellOracle cosine all donors / healthy-only: 0.394 / 0.421.
- Empirical p all / healthy: 0.030 / 0.040 (null percentile 98 / 97).
- BH q (across all hubs) all / healthy: 0.174 / 0.325 -> **does not pass BH**. Both scores come from one network, so this is consistency, not replication.
- Stress-gene flag: no.
- scGPT cosine all/healthy -0.118 / -0.122; p 0.683 / 0.657; does NOT agree. Weakest of the five: healthy-only p = 0.040 and all-donor p = 0.030, BH q 0.17/0.32; scGPT does not agree (p 0.68/0.66, cosine negative). Include only if capacity allows.

**Perturbation to run (loss of function).** CRISPRi (dCas9-KRAB, 2-3 guides) or siRNA pool against KLF3, versus non-targeting guide / scrambled siRNA. DGIdb: No DGIdb record (not found in DGIdb; 0 interactions, 0 approved drugs). No direct drug. Feasibility route: CRISPRi or siRNA against KLF3 (own reasoning).

**Cell model.** Primary aged human coronary artery smooth muscle cells, low passage (see preamble). Simulation was fitted on heart tissue SMC from this project's heart donors (27-75 y), not on cultured cells.

**Readouts.** Epigenetic clock and transcriptomic clock (neither confirmed as validated in cultured SMC), CDKN1A/CDKN2A, SA-beta-gal, SASP cytokines, and whether the predicted shift is recovered: KLF3 itself (-0.07) and a handful of genes (DLC1, SLC38A11, SORBS2, RYR2, LPP, DMD) with |shift| ~0.01: a very small predicted effect.

**Feasibility note.** Delivery into primary SMC by lentivirus (CRISPRi) or lipid/electroporated siRNA is routine for cultured cells but I have not checked efficiency for these cells (own reasoning). The computational signal is weak, so expect a small effect. *Worth pursuing* if knockdown is confirmed and, across >=3 donors, clock/senescence readouts move toward the young state beyond the non-targeting control and the predicted gene shifts show matching sign. *Drop* if knockdown works but no readout moves, or if changes follow the control TF or passage/proliferation differences.
