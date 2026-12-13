# PROPOSAL (untested): laboratory validation plan for perturbation candidates

**Status: untested proposal for a person to review. Nothing here has been run in a lab. No candidate is validated, and none is shown to rejuvenate cells or to be a drug target.**

## Shared preamble
- **Source:** `analysis_results/perturbation_20261210_065524` (CellOracle, heart only, pipeline run 20261210_052228) and `analysis_results/scgpt_20261210_072842` (scGPT, a second model view). Both logs were read first.
- **What the scores are:** exploratory direction-of-change metrics from one linear simulation (CellOracle 0.18.0) on a generic hg19 promoter base GRN, not heart-specific. 12 donors (4 young, 8 old; only 3 young and 3 old are healthy). Age is confounded with disease. Pseudotime showed no age trend.
- **Selection:** a candidate is shortlisted if its empirical p (vs random non-hub TFs) is <0.05 in both the all-donor and healthy-only scoring (`beats_null_both`), or <0.10 in both (`near_miss`). Hubs were picked for age-associated regulons, so beating random TFs partly reflects that selection. About 26 hubs were tested, so a few nominal p<0.05 are expected by chance.
- **No candidate passes BH correction** (BH q<0.05 in both scorings: 0 of 26). The smallest all-donor BH q is 0.129. Each candidate is a hypothesis for the bench only.
- **Counting:** each TF is counted once per cell type, in its pre-specified mode (KO if up with age, OE if down). KO and OE are mirror images in this linear model (correlation about -1), so they are not two pieces of evidence. The all-donor and healthy-only scores come from one network fitted on all donors, so agreement is consistency, not replication.
- **scGPT:** zero-shot, embedding-space, same hubs, donors and selection. It is a differently built view, not independent replication. Across all hubs, scGPT and CellOracle null percentiles are uncorrelated (Spearman 0.02; same cosine sign 13/26).
- **Stress genes:** ATF3 and JUND are flagged immediate-early/dissociation-stress TFs. Their expression changes within minutes of tissue handling, so an age-associated signal may be a dissection or protocol artifact (for example, differences in ischaemia or processing time between donors).
- **DGIdb:** queried via `https://dgidb.org/api/graphql` on 2026-12-10. Most TFs have no direct small-molecule drug; an empty or irrelevant result is expected and is not evidence about druggability in principle. Statements about delivery, feasibility, cell models and clocks below are **my own reasoning, not drug records**, and need checking against the literature.
- **Cell model caveat:** both candidates are cardiomyocyte candidates. Adult cardiomyocytes are post-mitotic and hard to culture, so the cell-model choice is the hardest part of the plan.

## 1. cardiomyocytes x ATF3: knockout (predicted loss_of_function)  [UNTESTED]
**Computational evidence (exploratory).**
- Pre-specified mode: knockout (activity goes up with age). Rank 1 of 26.
- CellOracle all donors: cosine 0.42, empirical p 0.011, BH q 0.129. Healthy only: cosine 0.53, p 0.021, BH q 0.274. Null has 94 TFs (only 94 eligible in cardiomyocytes), so the smallest possible p is about 0.01. Does not pass BH.
- `holds_healthy_only` is False: the TF's activity change with age does not hold in healthy donors alone. The cardiomyocyte pseudotime mostly separates donors rather than age.
- Stress-gene flag: **True**. ATF3 is an immediate-early stress gene; its age-up signal may reflect tissue handling or ischaemia time rather than ageing. It is also induced by cardiac stress, so a knockdown could change the stress response rather than ageing (my reasoning). Not dropped, but this is the main alternative explanation.
- scGPT (agree or not): all-donor cosine 0.16, p 0.317; healthy cosine 0.36, p 0.034. scGPT is nominal-significant only in the healthy-only scoring (p<0.05) and not in the all-donor scoring, so it does **not** agree (not p<0.10 in both).
- DGIdb: 2 interactions, 2 approved drugs (progesterone, trofinetide; Drug Repurposing Hub / NCI). Neither record has a stated directionality or interaction type, so **neither is a documented ATF3 inhibitor**; they are not usable as a matching drug.

**Perturbation to run.** Loss of function: CRISPRi (dCas9-KRAB) or siRNA/ASO knockdown of ATF3; partial knockdown is closer to what the model simulates than a full knockout. No directionality-matched drug exists in DGIdb, so use genetic tools. A tractable upstream route (my reasoning) would be the stress-kinase pathways that induce ATF3 (e.g., JNK/p38), but that is non-specific. Controls: non-targeting guide or scrambled siRNA; a second independent guide/siRNA to rule out off-target effects; a literature-known stress TF as a comparator (e.g., knockdown of FOS or JUN, to check specificity vs general AP-1 loss).

**Cell model.** Primary adult human ventricular cardiomyocytes from aged donors (for example 60 years or older, ideally non-failing hearts), used unpassaged because they do not divide; alternatively aged human heart slices or engineered heart tissue. Match the donor age range to the project's old donors. iPSC-derived cardiomyocytes are fetal-like and would be a weak model of ageing (my reasoning). The simulation was fitted on heart tissue (nuclei/cells) from this project's donors, not on cultured cells, so the culture itself may shift stress-TF expression. Minimise handling time and include a no-perturbation, same-handling control.

**Readouts.**
- Transcriptomic age: bulk or single-cell RNA-seq scored with a transcriptomic clock. I could not confirm that any published transcriptomic clock has been validated in cultured adult human cardiomyocytes; a heart-specific signature built from this project's young-vs-old DE would be circular and should be tested on held-out donors.
- Epigenetic age: Horvath multi-tissue DNA-methylation clock. It was trained on many tissues, but I could not confirm validation in isolated or cultured cardiomyocytes, and post-mitotic cells change slowly, so a short experiment is unlikely to move it.
- Senescence markers: CDKN1A, CDKN2A (RT-qPCR); SA-beta-gal and SASP cytokines (IL6, IL1B, CXCL8) are less informative in post-mitotic cardiomyocytes (my reasoning). Add DNA-damage (gamma-H2AX) and stress/hypertrophy genes (NPPA, NPPB).
- Predicted shift: compare observed expression change with the young-minus-old gene shift in `perturbation_gene_effects_cardiomyocytes.csv` (TF = ATF3, KO), and report the rank correlation and direction agreement, with an off-target control for comparison.
- Also measure the other immediate-early genes, to see whether the effect is only a general stress response.

**Feasibility and decision rule (my reasoning).**
- Delivery: lentiviral or AAV CRISPRi or siRNA/LNP in primary cardiomyocytes; efficiency in primary cells is usually modest and must be checked by knockdown qPCR.
- Expected effect size: small. Cosines are 0.3 to 0.5 from a linear model with weak age signal, and the simulation cannot show feedback or protein-level effects.
- Worth pursuing if: knockdown is at least about 50%, and the observed shift correlates positively with the predicted shift, and it replicates with two guides across at least 3 aged donors, and it is not just a general stress response.
- Drop if: no correlation or opposite sign, or effects match any knockdown of an unrelated stress TF, or the age-up signal in ATF3 disappears when tissue handling time is matched between young and old samples.

## 2. cardiomyocytes x JUND: knockout (predicted loss_of_function)  [UNTESTED]
**Computational evidence (exploratory).**
- Pre-specified mode: knockout (activity goes up with age). Rank 2 of 26.
- CellOracle all donors: cosine 0.35, empirical p 0.032, BH q 0.129. Healthy only: cosine 0.32, p 0.084, BH q 0.438. Null has 94 TFs (only 94 eligible in cardiomyocytes), so the smallest possible p is about 0.01. Does not pass BH.
- `holds_healthy_only` is False: the TF's activity change with age does not hold in healthy donors alone. The cardiomyocyte pseudotime mostly separates donors rather than age.
- Stress-gene flag: **True**. JUND is an AP-1 member (JUN family), less rapidly induced than FOS/JUN but in the flagged family. The same artifact concern applies.
- scGPT (agree or not): all-donor cosine 0.36, p 0.119; healthy cosine 0.28, p 0.092. scGPT gives p<0.12 in both scorings, a weak lean in the same direction but not p<0.10 in both, so it does **not** clearly agree.
- DGIdb: 1 interaction, 1 approved drug (clozapine; NCI, 1 publication). No stated directionality or interaction type, so **not a documented JUND inhibitor**; not usable as a matching drug.

**Perturbation to run.** Loss of function: CRISPRi (dCas9-KRAB) or siRNA/ASO knockdown of JUND; partial knockdown is closer to what the model simulates than a full knockout. No directionality-matched drug exists in DGIdb, so use genetic tools. Upstream AP-1 signalling (JNK) is a possible but non-specific route (my reasoning). Controls: non-targeting guide or scrambled siRNA; a second independent guide/siRNA to rule out off-target effects; a literature-known AP-1 comparator (e.g., knockdown of JUN or FOS) to test whether any effect is JUND-specific.

**Cell model.** Primary adult human ventricular cardiomyocytes from aged donors (for example 60 years or older, ideally non-failing hearts), used unpassaged because they do not divide; alternatively aged human heart slices or engineered heart tissue. Match the donor age range to the project's old donors. iPSC-derived cardiomyocytes are fetal-like and would be a weak model of ageing (my reasoning). The simulation was fitted on heart tissue (nuclei/cells) from this project's donors, not on cultured cells, so the culture itself may shift stress-TF expression. Minimise handling time and include a no-perturbation, same-handling control.

**Readouts.**
- Transcriptomic age: bulk or single-cell RNA-seq scored with a transcriptomic clock. I could not confirm that any published transcriptomic clock has been validated in cultured adult human cardiomyocytes; a heart-specific signature built from this project's young-vs-old DE would be circular and should be tested on held-out donors.
- Epigenetic age: Horvath multi-tissue DNA-methylation clock. It was trained on many tissues, but I could not confirm validation in isolated or cultured cardiomyocytes, and post-mitotic cells change slowly, so a short experiment is unlikely to move it.
- Senescence markers: CDKN1A, CDKN2A (RT-qPCR); SA-beta-gal and SASP cytokines (IL6, IL1B, CXCL8) are less informative in post-mitotic cardiomyocytes (my reasoning). Add DNA-damage (gamma-H2AX) and stress/hypertrophy genes (NPPA, NPPB).
- Predicted shift: compare observed expression change with the young-minus-old gene shift in `perturbation_gene_effects_cardiomyocytes.csv` (TF = JUND, KO), and report the rank correlation and direction agreement, with an off-target control for comparison.
- Also measure the other immediate-early genes, to see whether the effect is only a general stress response.

**Feasibility and decision rule (my reasoning).**
- Delivery: lentiviral or AAV CRISPRi or siRNA/LNP in primary cardiomyocytes; efficiency in primary cells is usually modest and must be checked by knockdown qPCR.
- Expected effect size: small. Cosines are 0.3 to 0.5 from a linear model with weak age signal, and the simulation cannot show feedback or protein-level effects.
- Worth pursuing if: knockdown is at least about 50%, and the observed shift correlates positively with the predicted shift, and it replicates with two guides across at least 3 aged donors, and it is not just a general stress response.
- Drop if: no correlation or opposite sign, or effects match any knockdown of an unrelated stress TF, or the age-up signal in JUND disappears when tissue handling time is matched between young and old samples.

