# PROPOSED laboratory validation plan (untested; for human review)

**Status: proposal only.** Nothing here has been run in a laboratory or re-simulated. No candidate is validated, rejuvenating, or a drug target. Each item is a hypothesis for the bench that a person must review, adapt and run.

## Shared preamble

- **Source.** CellOracle perturbation run `analysis_results/perturbation_20261211_023734` (decision log read first); scGPT run `analysis_results/scgpt_20261211_030709` (log read) as a second model view. Candidates built by `src/07_validation/prioritize_candidates.py`, thresholds unchanged (empirical p < 0.05 in both scorings = beats null; near miss = both p < 0.10).
- **What the scores are.** Exploratory direction-of-change cosines from one linear CellOracle model on a generic hg19 promoter base GRN (not cell-type specific, no ATAC). Empirical p is relative to 100 random TFs in the same model (null TFs not matched on expression or out-degree). Each TF is counted once per cell type, in its pre-specified mode only (here knockout, because activity rises with age). KO and OE are mirror images (effect correlation about -1), so they are not two pieces of support.
- **Donors.** Heart only: 12 donors after excluding Sample_1941 (age 9); 4 young (<53; ages 27, 39, 40, 44) vs 8 old (53-75); healthy-only 3 young (39, 40, 44) vs 3 old (68, 71, 75). The healthy-only score uses the network fitted on all donors, so agreement with the all-donor score is consistency, not replication. scGPT smooth-muscle used 4 vs 4 donors, 30 cells per donor.
- **Selection.** Hubs were chosen by age-associated activity and their targets were put in the gene space, so beating random TFs is partly selection. No regulon was BH-significant in the GRN stage.
- **Multiple testing.** **0 of 41 simulated candidates pass BH** (smallest q = 0.138 all-donor, 0.203 healthy-only for these five). Treat every candidate below as a hypothesis.
- **Brain.** Brain is in scope but was not simulated (pseudotime skipped it: only one healthy young donor, and MS confounds age). No brain candidate exists. Tissues were never pooled.
- **Stress genes.** None of the five shortlisted TFs is an immediate-early/dissociation-stress TF. Flagged hubs outside the shortlist are listed in the decision log.
- **Shared caveat for all five.** All are smooth muscle cell (SMC) candidates from one cell type and one tissue. KLF7, KLF12 and KLF3 are related KLF family members and may share motifs in the generic base GRN (my own reasoning), so their scores are probably not independent of each other.
- **Clocks (my own recollection; I could not confirm these from this project or by searching).** Epigenetic: Horvath multi-tissue clock (2013) and Horvath skin-and-blood clock (2018) were built on many tissues/cultured cells, but I could not confirm validation in primary smooth muscle cells. Transcriptomic: bulk multi-tissue clocks (e.g. GTEx-based RNAAgeCalc) include artery/heart tissue but I could not confirm they work on cultured SMCs or on single-cell data. Single-cell aging clocks I know of are mostly immune/blood. So **no clock is confirmed for cultured human SMCs**; a pilot to check that the clock separates young-donor from old-donor SMCs is a required first step.
- **Cell model caveat (my reasoning).** Cultured SMCs drift towards a proliferative, synthetic phenotype and lose contractile genes (e.g. ACTA2, TPM2) within a few passages; since the simulated shifts are in contractile/cytoskeletal genes, use the lowest feasible passage and record the contractile marker state.
- **DGIdb** (`https://dgidb.org/api/graphql`, queried 2026-12-11, cache `analysis_results/validation_cache/dgidb_cache.json`) worked. Empty results for TFs are the expected answer.
- **Common design for all sections (my proposal).** Cell model: primary human aortic or coronary-artery SMC from old donors (suggest ≥65 y) and young donors (≤40 y) as an age reference, passage ≤ P4-5, ≥3 donors per age group, ≥3 independent replicates each. The simulation was fitted on SMCs from this project's **heart** donors (10x 5' v1), so vascular SMCs from a different bed are a proxy; if available, heart-derived (e.g. cardiac/coronary) SMCs are closer. Controls: non-targeting sgRNA (CRISPRi) or scrambled siRNA; a positive control for knockdown efficiency (qPCR/Western on the target); a literature-known aging/SMC-relevant TF where one fits. Readouts: transcriptomic and epigenetic clock (see above), CDKN1A/CDKN2A, SA-β-gal, SASP cytokines (IL6, CXCL8, IL1B, MMP3), contractile markers, and whether the predicted gene shift is recovered. The file `perturbation_gene_effects_heart_smooth_muscle_cells.csv` holds `mean_shift_old` (simulated change in old cells after KO); to test "young-minus-old shift recovered", compare the observed KO-minus-control change to the young-minus-old difference in the donor data, e.g. by cosine/sign agreement on the listed genes. Pre-specify the success criteria below before running.


## 1. heart smooth muscle cells × KLF7 — untested proposal

*Hypothesis for the bench; not validated.*

**Computational evidence (CellOracle, pre-specified mode: knockout; activity up with age).**
- Cosine (young-minus-old direction): all donors 0.603, healthy-only 0.656 (same sign: True).
- Empirical p vs 100 random TFs: 0.010 (all) / 0.010 (healthy); null percentile 100 / 100.
- BH q across all hubs: 0.138 (all) / 0.203 (healthy) → **does not pass BH**.
- Stress-gene flag: no. Activity holds in healthy-only donors: False.
- scGPT (second model, same hubs/donors, so consistency only): cosine 0.509 / 0.427, empirical p 0.032 / 0.032 (all / healthy) → **agrees** (both p<0.10).
- Largest simulated shifts in old SMC after KO (mean_shift_old, all-donor set): RYR2, SORBS1, SORBS2, PDLIM5, MBNL1, KCNMA1, COL4A1 (all lowered). The KO also lowers KLF7 itself, as set by the simulation.

**Perturbation (predicted loss of function).** CRISPRi or RNAi against KLF7. CRISPRi (dCas9-KRAB) via lentivirus, or siRNA/LNP for a transient knockdown (my reasoning on feasibility: primary SMCs transduce with lentivirus but at lower efficiency at late passage; siRNA is the simpler first pass). DGIdb: gene not found, 0 interactions, 0 approved drugs (expected for a TF; not evidence it is undruggable). Controls: non-targeting guide or scrambled siRNA; knockdown check by qPCR; a literature-known SMC/aging TF as a positive control (e.g. a KLF family member with documented SMC function, my suggestion). No overexpression arm is needed: OE is the mirror image of KO in this model and is not extra support.

**Cell model.** Primary aged human SMCs (see shared design above); simulation fitted on heart SMCs from this project's heart donors (ages 27-75).

**Readouts.** Transcriptomic and/or methylation clock (none confirmed for cultured SMCs; pilot first), CDKN1A/CDKN2A, SA-β-gal, SASP cytokines, contractile markers, and recovery of the predicted gene shift from `perturbation_gene_effects_heart_smooth_muscle_cells.csv`.

**Feasibility.** Expect at most a modest effect given 12 donors, a generic GRN and no BH-significance; a null result would be unsurprising. Pursue only if KO shifts the clock and/or senescence readouts toward the young-donor reference, with the predicted gene shift recovered (same sign) beyond control variability across ≥3 donors; drop if there is no shift, an opposite shift, or only a cell-state (de-differentiation/toxicity) effect.


## 2. heart smooth muscle cells × THRB — untested proposal

*Hypothesis for the bench; not validated.*

**Computational evidence (CellOracle, pre-specified mode: knockout; activity up with age).**
- Cosine (young-minus-old direction): all donors 0.528, healthy-only 0.577 (same sign: True).
- Empirical p vs 100 random TFs: 0.020 (all) / 0.020 (healthy); null percentile 99 / 99.
- BH q across all hubs: 0.138 (all) / 0.203 (healthy) → **does not pass BH**.
- Stress-gene flag: no. Activity holds in healthy-only donors: True.
- scGPT (second model, same hubs/donors, so consistency only): cosine 0.457 / 0.398, empirical p 0.032 / 0.032 (all / healthy) → **agrees** (both p<0.10).
- Largest simulated shifts after KO: TPM2, SORBS2, MTHFD1L, CNTN4, DMD, LPP, SYNPO2 (all lowered).

**Perturbation (predicted loss of function).** CRISPRi or RNAi against THRB. CRISPRi (dCas9-KRAB) via lentivirus, or siRNA/LNP for a transient knockdown (my reasoning on feasibility: primary SMCs transduce with lentivirus but at lower efficiency at late passage; siRNA is the simpler first pass). DGIdb: 109 interactions, 28 approved drugs. The records with a stated direction are mainly **agonists** (ACTIVATING; e.g. resmetirom, levothyroxine, liothyronine, tiratricol), i.e. the opposite direction to the predicted loss of function, so they do **not** match and are not proposed. Only 1 INHIBITORY record (NH-3, not approved). The ~93 records with no stated direction (mostly DTC, e.g. anthracyclines, methylene blue) are likely non-specific and are not proposed as perturbations. Note that thyroid-hormone receptor beta antagonism in cells is, as far as I know, an experimental tool-compound area (my own reasoning, not from DGIdb). Controls: non-targeting guide or scrambled siRNA; knockdown check by qPCR; a literature-known SMC/aging TF as a positive control (e.g. a KLF family member with documented SMC function, my suggestion). No overexpression arm is needed: OE is the mirror image of KO in this model and is not extra support.

**Cell model.** Primary aged human SMCs (see shared design above); simulation fitted on heart SMCs from this project's heart donors (ages 27-75).

**Readouts.** Transcriptomic and/or methylation clock (none confirmed for cultured SMCs; pilot first), CDKN1A/CDKN2A, SA-β-gal, SASP cytokines, contractile markers, and recovery of the predicted gene shift from `perturbation_gene_effects_heart_smooth_muscle_cells.csv`.

**Feasibility.** Expect at most a modest effect given 12 donors, a generic GRN and no BH-significance; a null result would be unsurprising. Pursue only if KO shifts the clock and/or senescence readouts toward the young-donor reference, with the predicted gene shift recovered (same sign) beyond control variability across ≥3 donors; drop if there is no shift, an opposite shift, or only a cell-state (de-differentiation/toxicity) effect.


## 3. heart smooth muscle cells × KLF12 — untested proposal

*Hypothesis for the bench; not validated.*

**Computational evidence (CellOracle, pre-specified mode: knockout; activity up with age).**
- Cosine (young-minus-old direction): all donors 0.458, healthy-only 0.488 (same sign: True).
- Empirical p vs 100 random TFs: 0.020 (all) / 0.020 (healthy); null percentile 99 / 99.
- BH q across all hubs: 0.138 (all) / 0.203 (healthy) → **does not pass BH**.
- Stress-gene flag: no. Activity holds in healthy-only donors: False.
- scGPT (second model, same hubs/donors, so consistency only): cosine -0.043 / -0.164, empirical p 0.516 / 0.742 (all / healthy) → **does not agree** (not both p<0.10).
- Largest simulated shifts after KO: RGS6, ZBTB16, DMD, PRKG1, ZFPM2, SDK1, DTNA (all lowered). Shifts here are the largest of the five, but the scGPT view does not agree.

**Perturbation (predicted loss of function).** CRISPRi or RNAi against KLF12. CRISPRi (dCas9-KRAB) via lentivirus, or siRNA/LNP for a transient knockdown (my reasoning on feasibility: primary SMCs transduce with lentivirus but at lower efficiency at late passage; siRNA is the simpler first pass). DGIdb: 2 interactions, 2 approved drugs (gimeracil, sorafenib; PRISM screen records, no interaction type or direction given). Sorafenib is a multi-kinase inhibitor; these records are not evidence of direct KLF12 inhibition and no drug is proposed. Controls: non-targeting guide or scrambled siRNA; knockdown check by qPCR; a literature-known SMC/aging TF as a positive control (e.g. a KLF family member with documented SMC function, my suggestion). No overexpression arm is needed: OE is the mirror image of KO in this model and is not extra support.

**Cell model.** Primary aged human SMCs (see shared design above); simulation fitted on heart SMCs from this project's heart donors (ages 27-75).

**Readouts.** Transcriptomic and/or methylation clock (none confirmed for cultured SMCs; pilot first), CDKN1A/CDKN2A, SA-β-gal, SASP cytokines, contractile markers, and recovery of the predicted gene shift from `perturbation_gene_effects_heart_smooth_muscle_cells.csv`.

**Feasibility.** Expect at most a modest effect given 12 donors, a generic GRN and no BH-significance; a null result would be unsurprising. Pursue only if the KO moves the clock/senescence readouts toward the young-donor reference with the gene shift matching; drop if no shift beyond control variability. Because scGPT disagrees, treat as lower priority.


## 4. heart smooth muscle cells × MAFK — untested proposal

*Hypothesis for the bench; not validated.*

**Computational evidence (CellOracle, pre-specified mode: knockout; activity up with age).**
- Cosine (young-minus-old direction): all donors 0.434, healthy-only 0.469 (same sign: True).
- Empirical p vs 100 random TFs: 0.020 (all) / 0.020 (healthy); null percentile 99 / 99.
- BH q across all hubs: 0.138 (all) / 0.203 (healthy) → **does not pass BH**.
- Stress-gene flag: no. Activity holds in healthy-only donors: False.
- scGPT (second model, same hubs/donors, so consistency only): cosine 0.080 / 0.019, empirical p 0.355 / 0.419 (all / healthy) → **does not agree** (not both p<0.10).
- Simulated gene shifts are tiny (largest non-target shift about -0.02: ACTA2, COL4A1, RYR2), so a measurable effect is doubtful even if the direction is right.

**Perturbation (predicted loss of function).** CRISPRi or RNAi against MAFK. CRISPRi (dCas9-KRAB) via lentivirus, or siRNA/LNP for a transient knockdown (my reasoning on feasibility: primary SMCs transduce with lentivirus but at lower efficiency at late passage; siRNA is the simpler first pass). DGIdb: 1 interaction, 1 approved drug (rifampin; ClinPGx pharmacogenomic record, no direction, 1 publication). Not a plausible MAFK inhibitor; no drug is proposed. Controls: non-targeting guide or scrambled siRNA; knockdown check by qPCR; a literature-known SMC/aging TF as a positive control (e.g. a KLF family member with documented SMC function, my suggestion). No overexpression arm is needed: OE is the mirror image of KO in this model and is not extra support.

**Cell model.** Primary aged human SMCs (see shared design above); simulation fitted on heart SMCs from this project's heart donors (ages 27-75).

**Readouts.** Transcriptomic and/or methylation clock (none confirmed for cultured SMCs; pilot first), CDKN1A/CDKN2A, SA-β-gal, SASP cytokines, contractile markers, and recovery of the predicted gene shift from `perturbation_gene_effects_heart_smooth_muscle_cells.csv`.

**Feasibility.** The weak computational signal and tiny simulated gene shifts suggest a small or undetectable effect; power the experiment for small effects or deprioritise. Pursue only if KO shifts the clock and/or senescence readouts toward the young-donor reference, with the predicted gene shift recovered (same sign) beyond control variability across ≥3 donors; drop if there is no shift, an opposite shift, or only a cell-state (de-differentiation/toxicity) effect.


## 5. heart smooth muscle cells × KLF3 — untested proposal

*Hypothesis for the bench; not validated.*

**Computational evidence (CellOracle, pre-specified mode: knockout; activity up with age).**
- Cosine (young-minus-old direction): all donors 0.394, healthy-only 0.421 (same sign: True).
- Empirical p vs 100 random TFs: 0.030 (all) / 0.040 (healthy); null percentile 98 / 97.
- BH q across all hubs: 0.174 (all) / 0.325 (healthy) → **does not pass BH**.
- Stress-gene flag: no. Activity holds in healthy-only donors: True.
- scGPT (second model, same hubs/donors, so consistency only): cosine 0.118 / 0.098, empirical p 0.290 / 0.355 (all / healthy) → **does not agree** (not both p<0.10).
- Simulated gene shifts are tiny (largest non-target about 0.015: DLC1, SLC38A11), so a measurable effect is doubtful.

**Perturbation (predicted loss of function).** CRISPRi or RNAi against KLF3. CRISPRi (dCas9-KRAB) via lentivirus, or siRNA/LNP for a transient knockdown (my reasoning on feasibility: primary SMCs transduce with lentivirus but at lower efficiency at late passage; siRNA is the simpler first pass). DGIdb: gene not found, 0 interactions, 0 approved drugs (expected for a TF; not evidence it is undruggable). Controls: non-targeting guide or scrambled siRNA; knockdown check by qPCR; a literature-known SMC/aging TF as a positive control (e.g. a KLF family member with documented SMC function, my suggestion). No overexpression arm is needed: OE is the mirror image of KO in this model and is not extra support.

**Cell model.** Primary aged human SMCs (see shared design above); simulation fitted on heart SMCs from this project's heart donors (ages 27-75).

**Readouts.** Transcriptomic and/or methylation clock (none confirmed for cultured SMCs; pilot first), CDKN1A/CDKN2A, SA-β-gal, SASP cytokines, contractile markers, and recovery of the predicted gene shift from `perturbation_gene_effects_heart_smooth_muscle_cells.csv`.

**Feasibility.** The weak computational signal and tiny simulated gene shifts suggest a small or undetectable effect; power the experiment for small effects or deprioritise. Pursue only if KO shifts the clock and/or senescence readouts toward the young-donor reference, with the predicted gene shift recovered (same sign) beyond control variability across ≥3 donors; drop if there is no shift, an opposite shift, or only a cell-state (de-differentiation/toxicity) effect.
