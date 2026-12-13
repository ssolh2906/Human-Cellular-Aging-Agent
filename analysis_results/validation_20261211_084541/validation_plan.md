# PROPOSED laboratory validation plan (untested; for human review)

Perturbation run read: `analysis_results/perturbation_20261211_082549` (decision log read first). scGPT folder `analysis_results/scgpt_20261211_084103`: **all four cell-type runs failed** (TypeError on a categorical gene-symbol column; `scgpt_summary.csv` is empty), so there are no scGPT scores here. This is a failed run, not disagreement between models.

## Read this first
- This is a **proposal**. Nothing here has been tested, no wet-lab work was done and no new simulation was run. A person must review it before any experiment.
- Scores come from one linear CellOracle model with a generic hg19 promoter base GRN (not brain-specific), fitted on **7 brain donors** (young <50: 3443, 3447, 3458; old >=50: 3444, 3450, 3455, 3460; ages 34-68). Three donors are multiple-sclerosis (3443, 3444, 3447), so age and disease are mixed. Healthy-only scoring uses **1 young healthy donor (3458)** vs 3 old healthy (oligodendrocytes: 1 vs 2).
- The scores are direction-of-change cosines against a young-minus-old signature taken from the same donors. They are not significance tests. The empirical p is relative to 58-79 random TFs from the same model (smallest possible p about 0.013-0.017), not matched on expression or out-degree. Hubs were chosen for age-associated activity, so beating random TFs partly reflects selection.
- Each TF is counted once per cell type, in its pre-specified mode (all shortlisted TFs are over-expression, because their activity is lower in old cells). KO and OE are mirror images (correlation -0.92 to -1.0), so they are not two pieces of support. The all-donor and healthy-only scores come from one network fitted on all donors: their agreement is consistency, not replication.
- **No candidate passes BH q<0.05 in both scorings** (q 0.048-0.071). Six rows have empirical p<0.05 in both scorings; there are no near misses. Shortlist = 6 (cell type x TF) rows, 5 unique genes. They are hypotheses for the bench.
- Immediate-early / stress flag: FOS (OPC, oligodendrocytes) and ATF2 (OPC) are flagged. The perturbation log says FOS/JUN/JUND/ATF2 signals are driven by the single young healthy donor, so tissue handling, post-mortem interval or donor effects may explain them.
- Drug records (DGIdb, queried via https://dgidb.org/api/graphql) carry no interaction type or directionality for any of the five genes. No drug is proposed as an activator or inhibitor. Statements about delivery, feasibility and cell models are my own reasoning, not database records.
- Tissue: all candidates were fitted on brain donors of this project (10x 3' v2). Tissues were not pooled.
- Gene-level predicted shifts are in `perturbation_gene_effects_<tag>.csv` (column `mean_shift_old`); these are model-internal units, not comparable between cell types.

## Shared readout and control notes (my suggestions)
- Controls: non-targeting control for every perturbation (non-targeting gRNA with dCas9-activator; for mRNA, a GFP/non-coding mRNA; empty vector), plus an assay-positive control for the readouts (e.g. irradiation- or etoposide-induced senescence) to show the readouts can move.
- Transcriptomic clocks: I can propose BiT age (Meyer and Schumacher 2021, bulk RNA-seq) and a score of the cells against this project's own young-minus-old signature. The own-signature score is circular (same donors) and only checks the model. **I could not confirm that BiT age is validated in cultured human astrocytes, OPCs, oligodendrocytes or iPSC-derived neurons.**
- Epigenetic clocks: Horvath 2013 multi-tissue clock and a cortex-specific clock (Shireby 2020) are options. From memory, both were built on bulk post-mortem tissue; **I could not confirm validation in cultured brain cell types.** iPSC-derived cells are largely age-reset, so a methylation clock has little dynamic range there.
- Senescence readouts: CDKN1A, CDKN2A, SA-beta-gal, SASP (IL6, IL1B, CXCL8, MMP3), LMNB1 loss. Neurons are post-mitotic, so these are hard to read in neurons.
- Dissociation/stress control for FOS/ATF2: compare cells after matched handling, include a stress-inhibitor or time-course control, and check that the effect holds when baseline IEG levels are matched.

## 1. oligodendrocyte progenitor cells x FOS (UNTESTED proposal)

**Computational evidence (CellOracle, exploratory):**
- Pre-specified mode: overexpression (activity down with age; predicted lab direction gain_of_function). KO/OE correlation -1.000: not counted twice.
- Reversal cosine: all-donor 0.113, healthy-only 0.142.
- Empirical p (n null TFs 79): all-donor 0.013, healthy-only 0.013.
- BH q across all types: all-donor 0.056, healthy-only 0.048. **Does not pass BH q<0.05 in both.**
- **Stress-gene flag: yes.** FOS is an immediate-early TF; its lower activity in old cells could reflect dissection/handling, post-mortem interval or the single young healthy donor rather than aging. Keep it on the shortlist only as a flagged candidate; interpret any result with the stress controls above.
- scGPT: did not run successfully (all runs failed); no agreement or disagreement can be stated.
- Predicted gene shifts: FOS shift predicted for itself is 0.275, then small shifts (<=0.03) in LHFPL3, SLC35F1, NLGN1, MALAT1, RBFOX1. The cosine is small (0.11/0.14).

**Perturbation to run:** gain of function. CRISPRa (dCas9-activator with 2-3 independent gRNAs) or FOS mRNA/LNP, with non-targeting gRNA / control mRNA as control. DGIdb: 20 interactions, 9 approved drugs (BACLOFEN; BROMOCRIPTINE MESYLATE; DEHYDRATED ALCOHOL; NIMODIPINE; PACLITAXEL PROTEIN-BOUND; PHENOBARBITAL; PILOCARPINE HYDROCHLORIDE; THROMBIN ALFA; URSODIOL). The records give no interaction type or directionality, so none is shown to be an activator; **no drug is proposed**. Use CRISPRa or mRNA/LNP (my reasoning).

**Cell model:** primary human OPCs, low passage (<=P4) or iPSC-derived OPCs. Commercial primary OPCs are often fetal-derived; check the lot's donor age (I could not confirm adult-aged sources). Simulation was fitted on OPCs from this project's brain donors (3 young / 4 old, ages 34-68). Literature positive control (my suggestion): a TF with a published role in the cell type's aging or maturation, chosen by the reviewer.

**Readouts:** a transcriptomic clock (BiT age and/or own-signature score) and a methylation clock (not confirmed in this cell type); CDKN1A/CDKN2A, SA-beta-gal, SASP; RNA-seq to test whether the predicted young-minus-old shift in `perturbation_gene_effects_brain_oligodendrocyte_progenitor_cells.csv` is recovered (sign agreement and rank correlation of the predicted vs observed shift, against random gene sets). Confirm FOS was actually raised (qPCR/RNA-seq).

**Feasibility and decision rule (my reasoning):** FOS is an immediate-early gene with a short mRNA/protein half-life, so stable CRISPRa gives a constant level unlike its normal pulsed expression (my reasoning); consider inducible CRISPRa. A raised FOS can itself cause stress or proliferation changes. The computational signal is weak (cosine 0.13 on average, q>0.05, 1 young healthy donor), so expect small or no effects; use at least 3 independent cell lots/replicates. Worth pursuing if the target is raised, the predicted shift is recovered in direction, and a clock or senescence readout moves the intended way beyond control variation without more toxicity. Drop if there is no target engagement, no shift recovery, the effect depends on stress/handling, or readouts worsen.

## 2. oligodendrocytes x FOS (UNTESTED proposal)

**Computational evidence (CellOracle, exploratory):**
- Pre-specified mode: overexpression (activity down with age; predicted lab direction gain_of_function). KO/OE correlation -1.000: not counted twice.
- Reversal cosine: all-donor 0.134, healthy-only 0.185.
- Empirical p (n null TFs 58): all-donor 0.017, healthy-only 0.017.
- BH q across all types: all-donor 0.056, healthy-only 0.048. **Does not pass BH q<0.05 in both.**
- **Stress-gene flag: yes.** FOS is an immediate-early TF; its lower activity in old cells could reflect dissection/handling, post-mortem interval or the single young healthy donor rather than aging. Keep it on the shortlist only as a flagged candidate; interpret any result with the stress controls above.
- scGPT: did not run successfully (all runs failed); no agreement or disagreement can be stated.
- Predicted gene shifts: Predicted shifts other than FOS itself (0.064) are tiny (<=0.011, e.g. NRXN3, CADM2). Cosine small (0.13/0.19).

**Perturbation to run:** gain of function. CRISPRa (dCas9-activator with 2-3 independent gRNAs) or FOS mRNA/LNP, with non-targeting gRNA / control mRNA as control. DGIdb: 20 interactions, 9 approved drugs (BACLOFEN; BROMOCRIPTINE MESYLATE; DEHYDRATED ALCOHOL; NIMODIPINE; PACLITAXEL PROTEIN-BOUND; PHENOBARBITAL; PILOCARPINE HYDROCHLORIDE; THROMBIN ALFA; URSODIOL). The records give no interaction type or directionality, so none is shown to be an activator; **no drug is proposed**. Use CRISPRa or mRNA/LNP (my reasoning).

**Cell model:** iPSC-derived or primary human oligodendrocytes, low passage. Adult-aged primary sources are scarce (my reasoning). Simulation was fitted on oligodendrocytes from this project's brain donors (3 young / 3 old). Literature positive control (my suggestion): a TF with a published role in the cell type's aging or maturation, chosen by the reviewer.

**Readouts:** a transcriptomic clock (BiT age and/or own-signature score) and a methylation clock (not confirmed in this cell type); CDKN1A/CDKN2A, SA-beta-gal, SASP; RNA-seq to test whether the predicted young-minus-old shift in `perturbation_gene_effects_brain_oligodendrocytes.csv` is recovered (sign agreement and rank correlation of the predicted vs observed shift, against random gene sets). Confirm FOS was actually raised (qPCR/RNA-seq).

**Feasibility and decision rule (my reasoning):** FOS is an immediate-early gene with a short mRNA/protein half-life, so stable CRISPRa gives a constant level unlike its normal pulsed expression (my reasoning); consider inducible CRISPRa. A raised FOS can itself cause stress or proliferation changes. The computational signal is weak (cosine 0.16 on average, q>0.05, 1 young healthy donor), so expect small or no effects; use at least 3 independent cell lots/replicates. Worth pursuing if the target is raised, the predicted shift is recovered in direction, and a clock or senescence readout moves the intended way beyond control variation without more toxicity. Drop if there is no target engagement, no shift recovery, the effect depends on stress/handling, or readouts worsen.

## 3. oligodendrocyte progenitor cells x ATF2 (UNTESTED proposal)

**Computational evidence (CellOracle, exploratory):**
- Pre-specified mode: overexpression (activity down with age; predicted lab direction gain_of_function). KO/OE correlation -0.999: not counted twice.
- Reversal cosine: all-donor 0.142, healthy-only 0.074.
- Empirical p (n null TFs 79): all-donor 0.013, healthy-only 0.025.
- BH q across all types: all-donor 0.056, healthy-only 0.048. **Does not pass BH q<0.05 in both.**
- **Stress-gene flag: yes.** ATF2 is an immediate-early TF; its lower activity in old cells could reflect dissection/handling, post-mortem interval or the single young healthy donor rather than aging. Keep it on the shortlist only as a flagged candidate; interpret any result with the stress controls above.
- scGPT: did not run successfully (all runs failed); no agreement or disagreement can be stated.
- Predicted gene shifts: Largest predicted shifts after ATF2 (0.39): GPC6, KMT2C, CHD7, GPM6B, NCKAP1 (0.08-0.11). Healthy-only cosine is only 0.07.

**Perturbation to run:** gain of function. CRISPRa (dCas9-activator with 2-3 independent gRNAs) or ATF2 mRNA/LNP, with non-targeting gRNA / control mRNA as control. DGIdb: 6 interactions, 3 approved drugs (EFLORNITHINE; HYDROGEN PEROXIDE; STREPTOZOCIN). The records give no interaction type or directionality, so none is shown to be an activator; **no drug is proposed**. Use CRISPRa or mRNA/LNP (my reasoning).

**Cell model:** primary human OPCs, low passage (<=P4) or iPSC-derived OPCs. Commercial primary OPCs are often fetal-derived; check the lot's donor age (I could not confirm adult-aged sources). Simulation was fitted on OPCs from this project's brain donors (3 young / 4 old, ages 34-68). Literature positive control (my suggestion): a TF with a published role in the cell type's aging or maturation, chosen by the reviewer.

**Readouts:** a transcriptomic clock (BiT age and/or own-signature score) and a methylation clock (not confirmed in this cell type); CDKN1A/CDKN2A, SA-beta-gal, SASP; RNA-seq to test whether the predicted young-minus-old shift in `perturbation_gene_effects_brain_oligodendrocyte_progenitor_cells.csv` is recovered (sign agreement and rank correlation of the predicted vs observed shift, against random gene sets). Confirm ATF2 was actually raised (qPCR/RNA-seq).

**Feasibility and decision rule (my reasoning):** ATF2 activity depends on stress-kinase phosphorylation (JNK/p38), so raising the RNA may not raise activity (my reasoning); include a phospho-ATF2 readout. The computational signal is weak (cosine 0.11 on average, q>0.05, 1 young healthy donor), so expect small or no effects; use at least 3 independent cell lots/replicates. Worth pursuing if the target is raised, the predicted shift is recovered in direction, and a clock or senescence readout moves the intended way beyond control variation without more toxicity. Drop if there is no target engagement, no shift recovery, the effect depends on stress/handling, or readouts worsen.

## 4. neurons x KLF9 (UNTESTED proposal)

**Computational evidence (CellOracle, exploratory):**
- Pre-specified mode: overexpression (activity down with age; predicted lab direction gain_of_function). KO/OE correlation -0.918: not counted twice.
- Reversal cosine: all-donor 0.627, healthy-only 0.670.
- Empirical p (n null TFs 69): all-donor 0.029, healthy-only 0.029.
- BH q across all types: all-donor 0.057, healthy-only 0.048. **Does not pass BH q<0.05 in both.**
- Stress-gene flag: no.
- scGPT: did not run successfully (all runs failed); no agreement or disagreement can be stated.
- Predicted gene shifts: Largest predicted shifts: RALYL, SLC17A7, NRGN, CALM1, RORB (all about 2 to 2.4). Large model-internal values do not mean a larger real effect.

**Perturbation to run:** gain of function. CRISPRa (dCas9-activator with 2-3 independent gRNAs) or KLF9 mRNA/LNP, with non-targeting gRNA / control mRNA as control. DGIdb: found, **0 interactions, 0 approved drugs** (expected for a TF, not evidence of undruggability). Feasible alternatives (my reasoning): CRISPRa or mRNA/LNP for over-expression, or a tractable upstream kinase/receptor if one is identified.

**Cell model:** iPSC-derived cortical neurons (age-reset, so aging readouts are weak) or directly induced neurons from aged adult fibroblasts (retain more age signatures; my recollection of the literature). Simulation was fitted on neurons from this project's brain donors (3 young / 4 old, ages 34-68, includes MS donors). Literature positive control (my suggestion): a TF with a published role in the cell type's aging or maturation, chosen by the reviewer.

**Readouts:** a transcriptomic clock (BiT age and/or own-signature score) and a methylation clock (not confirmed in this cell type); CDKN1A/CDKN2A, SA-beta-gal, SASP; RNA-seq to test whether the predicted young-minus-old shift in `perturbation_gene_effects_brain_neurons.csv` is recovered (sign agreement and rank correlation of the predicted vs observed shift, against random gene sets). Confirm KLF9 was actually raised (qPCR/RNA-seq).

**Feasibility and decision rule (my reasoning):** KLF9 is a zinc-finger TF with no recorded drug; use CRISPRa or mRNA/LNP. Neurons transduce poorly with LNP; AAV or lentiviral dCas9-activator is more practical in culture (my reasoning). The computational signal is weak (cosine 0.65 on average, q>0.05, 1 young healthy donor), so expect small or no effects; use at least 3 independent cell lots/replicates. Worth pursuing if the target is raised, the predicted shift is recovered in direction, and a clock or senescence readout moves the intended way beyond control variation without more toxicity. Drop if there is no target engagement, no shift recovery, the effect depends on stress/handling, or readouts worsen.

## 5. neurons x MEF2D (UNTESTED proposal)

**Computational evidence (CellOracle, exploratory):**
- Pre-specified mode: overexpression (activity down with age; predicted lab direction gain_of_function). KO/OE correlation -0.959: not counted twice.
- Reversal cosine: all-donor 0.519, healthy-only 0.567.
- Empirical p (n null TFs 69): all-donor 0.029, healthy-only 0.029.
- BH q across all types: all-donor 0.057, healthy-only 0.048. **Does not pass BH q<0.05 in both.**
- Stress-gene flag: no.
- scGPT: did not run successfully (all runs failed); no agreement or disagreement can be stated.
- Predicted gene shifts: Largest predicted shifts: CKB, RIT2, MEF2D, SERPINE2, YWHAH (1.0-1.5).

**Perturbation to run:** gain of function. CRISPRa (dCas9-activator with 2-3 independent gRNAs) or MEF2D mRNA/LNP, with non-targeting gRNA / control mRNA as control. DGIdb: 1 interactions, 1 approved drugs (METFORMIN). The records give no interaction type or directionality, so none is shown to be an activator; **no drug is proposed**. Use CRISPRa or mRNA/LNP (my reasoning).

**Cell model:** iPSC-derived cortical neurons (age-reset, so aging readouts are weak) or directly induced neurons from aged adult fibroblasts (retain more age signatures; my recollection of the literature). Simulation was fitted on neurons from this project's brain donors (3 young / 4 old, ages 34-68, includes MS donors). Literature positive control (my suggestion): a TF with a published role in the cell type's aging or maturation, chosen by the reviewer.

**Readouts:** a transcriptomic clock (BiT age and/or own-signature score) and a methylation clock (not confirmed in this cell type); CDKN1A/CDKN2A, SA-beta-gal, SASP; RNA-seq to test whether the predicted young-minus-old shift in `perturbation_gene_effects_brain_neurons.csv` is recovered (sign agreement and rank correlation of the predicted vs observed shift, against random gene sets). Confirm MEF2D was actually raised (qPCR/RNA-seq).

**Feasibility and decision rule (my reasoning):** MEF2D has one DGIdb record (metformin, ClinPGx, no direction recorded); I do not propose metformin as a MEF2D activator. Use CRISPRa or mRNA/LNP; neurons are best reached by lentivirus/AAV in culture (my reasoning). The computational signal is weak (cosine 0.54 on average, q>0.05, 1 young healthy donor), so expect small or no effects; use at least 3 independent cell lots/replicates. Worth pursuing if the target is raised, the predicted shift is recovered in direction, and a clock or senescence readout moves the intended way beyond control variation without more toxicity. Drop if there is no target engagement, no shift recovery, the effect depends on stress/handling, or readouts worsen.

## 6. neurons x GABPA (UNTESTED proposal)

**Computational evidence (CellOracle, exploratory):**
- Pre-specified mode: overexpression (activity down with age; predicted lab direction gain_of_function). KO/OE correlation -0.996: not counted twice.
- Reversal cosine: all-donor 0.413, healthy-only 0.459.
- Empirical p (n null TFs 69): all-donor 0.043, healthy-only 0.043.
- BH q across all types: all-donor 0.071, healthy-only 0.061. **Does not pass BH q<0.05 in both.**
- Stress-gene flag: no.
- scGPT: did not run successfully (all runs failed); no agreement or disagreement can be stated.
- Predicted gene shifts: Largest predicted shifts: ZNF804B, CHN1, RALYL, ABI1, SERINC1 (0.7-1.25).

**Perturbation to run:** gain of function. CRISPRa (dCas9-activator with 2-3 independent gRNAs) or GABPA mRNA/LNP, with non-targeting gRNA / control mRNA as control. DGIdb: 8 interactions, 5 approved drugs (CISPLATIN; CYCLOSPORINE; DOXORUBICIN HYDROCHLORIDE; OMAVELOXOLONE; VALPROIC ACID). The records give no interaction type or directionality, so none is shown to be an activator; **no drug is proposed**. Use CRISPRa or mRNA/LNP (my reasoning).

**Cell model:** iPSC-derived cortical neurons (age-reset, so aging readouts are weak) or directly induced neurons from aged adult fibroblasts (retain more age signatures; my recollection of the literature). Simulation was fitted on neurons from this project's brain donors (3 young / 4 old, ages 34-68, includes MS donors). Literature positive control (my suggestion): a TF with a published role in the cell type's aging or maturation, chosen by the reviewer.

**Readouts:** a transcriptomic clock (BiT age and/or own-signature score) and a methylation clock (not confirmed in this cell type); CDKN1A/CDKN2A, SA-beta-gal, SASP; RNA-seq to test whether the predicted young-minus-old shift in `perturbation_gene_effects_brain_neurons.csv` is recovered (sign agreement and rank correlation of the predicted vs observed shift, against random gene sets). Confirm GABPA was actually raised (qPCR/RNA-seq).

**Feasibility and decision rule (my reasoning):** GABPA is a broadly acting TF (also nuclear-respiratory-factor partner); over-expression may have wide, non-specific effects (my reasoning). Use dose-titrated CRISPRa or mRNA. The computational signal is weak (cosine 0.44 on average, q>0.05, 1 young healthy donor), so expect small or no effects; use at least 3 independent cell lots/replicates. Worth pursuing if the target is raised, the predicted shift is recovered in direction, and a clock or senescence readout moves the intended way beyond control variation without more toxicity. Drop if there is no target engagement, no shift recovery, the effect depends on stress/handling, or readouts worsen.
