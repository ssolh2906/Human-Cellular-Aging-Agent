# PROPOSAL: laboratory validation plan for in-silico perturbation candidates (UNTESTED)

**Status: proposal only. Nothing here has been run in a lab, and no candidate is validated.** A person has to review and run it. This stage did no new simulation and no wet-lab work. It filtered existing results and queried DGIdb.

## Shared preamble

- **Source:** `analysis_results/perturbation_20261209_055540` (CellOracle, heart). Candidates come from `candidate_table.csv` (same folder as this file).
- **Weak evidence.** The scores are exploratory direction-of-change metrics (cosine between the predicted old-cell shift and the young-minus-old signature) from one linear model. There are only 5 young and 7 old donors (3 vs 3 healthy) and a generic hg19 promoter base GRN, with no matched ATAC. **No candidate passes BH correction** (smallest q = 0.084 across all hubs; the three shortlisted have q 0.17-0.31). **No candidate beats the random-TF null at p<0.05 in both scorings.** The 3 shortlisted are *near misses* (both empirical p < 0.10). The smallest possible empirical p is about 0.01, from 100 random TFs.
- **Not independent support.** Each TF is counted once, in its pre-specified mode. KO and OE are mirror images of one linear model (effect correlation about -0.97 to -0.99), so they are not two pieces of evidence. The all-donor and healthy-only scores come from one network fitted on all donors, so their agreement is consistency, not replication. Hubs were picked for age-associated activity and their targets were added to the gene space, so beating random TFs is partly selection. Null TFs were not matched on expression or out-degree.
- **Stress genes.** Immediate-early and dissociation-stress TFs (FOS/FOSL/JUN/EGR/ATF/NR4A/KLF2/4/6/IER2/NFIL3) respond to tissue handling within minutes. An age signal in them may be a dissection or ischemia artifact. They are flagged below, not dropped.
- **Druggability (DGIdb, `https://dgidb.org/api/graphql`):** NFIA 0 interactions / 0 approved drugs; FOSL2 0 / 0; WT1 14 interactions / 7 approved drugs, none usable here (see WT1). An empty result is the expected answer for a TF. It does not show the gene is undruggable in principle.
- **Marking:** statements on delivery, feasibility, clocks and cell models are **my own reasoning or recollection**, not DGIdb records and not checked against the literature in this stage. Please verify them.
- **Simulation context:** the model was fitted on heart *tissue* single-cell data from this project's donors (healthy young 39-44 y, healthy old 68-75 y; groups split at 55 y). Cultured cells differ from tissue (loss of niche, culture-induced stress and senescence), so recovery of the predicted shift in culture is itself uncertain.
- **Clocks (proposed; validation in cardiac cells not confirmed by me):**
  - *Epigenetic:* Horvath skin-and-blood clock (2018), which I recall was built to work in cultured fibroblasts and endothelial cells. Horvath pan-tissue clock (2013) as a second option. I could not confirm validation in primary *cardiac* fibroblasts, cardiac endothelial cells or cardiomyocytes. Both are methylation-array based.
  - *Transcriptomic:* BiT age (Meyer & Schumacher 2021), or a clock refit on this project's old/young cells. I could not confirm validation in cultured cardiac cells. Any clock should be used as a relative readout (treated vs control, same donor, same passage), not as an absolute age.
  - Clock change of a few years is within typical assay noise; use at least 3 independent donor lines, each with technical replicates.
- **Common design:** non-targeting control (guide or siRNA) in every donor line and passage-matched; a positive control for "aging readouts can move" (transient OSK/OSKMLN partial reprogramming, which I recall was reported to lower epigenetic age in aged human fibroblasts and endothelial cells; verify) and a young-donor line as a reference; senescence panel = CDKN1A, CDKN2A (RT-qPCR), SA-beta-gal, SASP (IL6, IL1B, CXCL8, MMP3 by qPCR/ELISA), plus EdU/Ki67; cell-identity markers to confirm identity is kept; viability and TP53/proliferation checks as a tumor-risk screen.
- **Decision rule for all (set before the experiment):** pursue only if the knockdown/over-expression is confirmed at RNA and protein, the clock and at least one senescence marker move in the predicted direction in at least 2 of 3 donor lines, identity is kept and viability is intact. Drop if the clock and senescence readouts do not move or move the wrong way.

## 1. Cardiomyocytes x NFIA (gain of function)

**UNTESTED proposal. Exploratory computational hypothesis, not a result.**

**Computational evidence** (rank 1; near miss; not stress gene)
- Pre-specified mode: overexpression (NFIA activity down with age; holds in healthy-only: False in hub table).
- All-donor cosine 0.210 (percentile 95), empirical p 0.059, BH q 0.295.
- Healthy-only cosine 0.332 (percentile 97), empirical p 0.040, BH q 0.224.
- Same sign in both. NFIA regulon: 716 targets in the hub table. Simulation: 4 young / 7 old donors (2 / 3 healthy) in cardiomyocytes.
- Predicted largest shifts in old cells (mean shift, OE): NFIA itself +1.58 (the set point), ACTA1 -0.93, ACTC1 -0.72, NAV1 +0.53, PDZD2 +0.52, ATP2B4 -0.42. Much of the score may come from a few sarcomere/fetal-type genes; I have not checked whether this is a biologically meaningful direction.

**Perturbation**
- CRISPRa (dCas9-VPR or SAM) or NFIA mRNA by LNP, to roughly the level in young cells; use a dose series, not maximal expression. The model used a moderate OE target.
- DGIdb: no interactions, no approved drugs. No drug option. An upstream regulator was not identified from the data.
- Controls: non-targeting gRNA (CRISPRa) or a luciferase/GFP mRNA of the same LNP. Optional second NFI-family member (NFIB/NFIC) as a specificity check (my suggestion).

**Cell model**
- Adult primary human cardiomyocytes do not expand or keep phenotype in culture. Options (my reasoning): adult human heart tissue slices or engineered heart tissue from donors >= 65 y, or iPSC-derived cardiomyocytes as a fallback. iPSC-CMs are fetal-like and carry reset epigenetic age, so they are a poor model for an aging claim. Recommend tissue slices or EHT with aged donors, if available.
- The simulation was fitted on heart tissue (cardiomyocyte nuclei) from this project's donors.

**Readouts**
- Epigenetic clock (Horvath pan-tissue; not confirmed in cardiomyocytes) and a transcriptomic clock; CDKN1A/CDKN2A, SA-beta-gal (limited in post-mitotic cells), SASP genes; cardiac function readouts (calcium transients, contractility) and sarcomere genes.
- Recovery of predicted shift: RNA-seq of treated vs control; test whether the direction of change in the top predicted genes in `perturbation_gene_effects_cardiomyocytes.csv` (NFIA, overexpression) is recovered, and compute the same cosine against a measured young-minus-old signature.

**Feasibility**
- Delivery to cardiomyocytes: AAV (e.g. AAV9) or LNP; in slices, penetration is a problem. Cost and difficulty: high.
- Expected effect: small and uncertain given p about 0.04-0.06 and q > 0.2. A negative result would be a common outcome.
- Pursue if: NFIA up lifts the clock and the sarcomere/stress readouts toward the young reference without a loss of contractile function. Drop if: no change, or loss of cardiomyocyte identity or function.


## 2. Fibroblasts x FOSL2 (loss of function) - STRESS-GENE FLAG

**UNTESTED proposal. Exploratory computational hypothesis, not a result.**

**Computational evidence** (rank 2; near miss; **stress_gene = True**)
- Pre-specified mode: knockout (FOSL2 activity up with age; healthy-only direction holds).
- All-donor cosine 0.153 (percentile 94), empirical p 0.069, BH q 0.295.
- Healthy-only cosine 0.507 (percentile 100), empirical p 0.010, BH q 0.168.
- The weak all-donor and strong healthy-only values come from one network, and healthy-only has only 3 vs 3 donors. Cosine 0.15 is small.
- **Stress-gene caution.** FOSL2 is an AP-1 member, an immediate-early-type TF. Its age-associated rise and its regulon's age-up markers (13 up markers, including NR4A1, NR4A2, ZNF331, ELL2) are of the kind induced by tissue handling or ischemia time. The signal may reflect procurement or dissociation, not age. Check whether young and old donors differ in ischemic time or processing (not available in this stage). FOSL2 also appears in cardiomyocytes (cosine negative) and pericytes (p 0.2), so it is not consistent across cell types.
- Predicted largest shifts in old cells (KO): ABI3BP -0.14, ADH1B -0.13, NNMT -0.13, LINC-PINT -0.12, FOSL2 -0.12 (set point), MYH7 -0.11, DCN -0.10. Effects are small (<0.15 log units).

**Perturbation**
- CRISPRi (dCas9-KRAB) or siRNA pool against FOSL2. CRISPRi/RNAi is the right match to the predicted loss of function.
- DGIdb: 0 interactions, 0 approved drugs (cached query from 2026-12-07). Feasible alternative (my reasoning): AP-1 activity is controlled by MAPK/ERK/JNK signalling, so a kinase-inhibitor arm could be considered, but these are not specific to FOSL2 and are not DGIdb records for this gene.
- Controls: non-targeting gRNA or scrambled siRNA; FOS or JUN knockdown as a related AP-1 comparator (and a known stress-response reference; AP-1 role in senescence enhancers recalled from the literature, unverified); a handling-stress control: measure FOSL2 and NR4A1/2 in cultured cells with and without a brief stress trigger, to see whether the culture baseline resembles tissue.

**Cell model**
- Primary human cardiac fibroblasts, donors >= 65 y (project healthy old range 68-75 y) versus donors 35-45 y (project healthy young 39-44 y), early passage (P2-P4, to limit culture senescence), at least 3 donors per group.
- Note the simulation was fitted on heart tissue from this project's donors, not on cultured fibroblasts. Culture itself strongly changes AP-1 activity; fibroblasts activated on plastic may show high FOSL2 regardless of age.

**Readouts**
- Epigenetic clock (Horvath skin-and-blood; I recall it applies to cultured fibroblasts; not confirmed in cardiac fibroblasts) and a transcriptomic clock; CDKN1A, CDKN2A, SA-beta-gal, SASP (IL6, CXCL8, MMP3); myofibroblast markers (ACTA2, COL1A1) to see if activation changes.
- Recovery of predicted shift: compare treated-vs-control RNA-seq with `perturbation_gene_effects_fibroblasts.csv` (FOSL2, knockout); check specifically whether DCN, NNMT, ADH1B and ABI3BP move as predicted.

**Feasibility**
- Delivery: lentiviral CRISPRi or siRNA lipofection works well in primary fibroblasts (my reasoning). Cost: low-moderate.
- Expected effect: small; p 0.07-0.01, q 0.17-0.30. Because this is a stress gene, a null or opposite result would not be surprising.
- Pursue if: knockdown moves the clock and senescence markers in at least 2 of 3 aged lines, and the effect is not simply reduced proliferation or activation. Drop if: nothing moves, or if FOSL2 is only high after handling in the assay.


## 3. Fibroblasts x WT1 (loss of function)

**UNTESTED proposal. Exploratory computational hypothesis, not a result.**

**Computational evidence** (rank 3; near miss; not a flagged stress gene, but see below)
- Pre-specified mode: knockout (WT1 activity up with age; healthy-only holds: False in hub table).
- All-donor cosine 0.287 (percentile 100), empirical p 0.010, BH q 0.084.
- Healthy-only cosine 0.332 (percentile 91), empirical p 0.099, BH q 0.264.
- Highest all-donor cosine of the three, but it does not reach p<0.05 in healthy-only scoring and fails BH. WT1 regulon: 295 old-cell links in the model, 60 targets in the hub table, 12 age-up markers.
- **Stress-like regulon.** WT1's age-up markers include NR4A1, NR4A2, NR4A3, NFIL3 and ZNF331, which are stress-type genes. The predicted top shifts are NR4A1, ZNF331, ELL2 (all about -0.03). The reversal score may partly track stress-gene changes, so the same handling-artifact worry applies even though WT1 itself is not flagged.
- **Very low expression.** Mean WT1 expression in old fibroblasts is 0.02 (log-normalized), so the TF is barely detected in this dataset. Predicted shifts are tiny (< 0.03 log units).

**Perturbation**
- CRISPRi or siRNA against WT1. Confirm WT1 is expressed at all in the cultured cells first (qPCR); if it is not, there is nothing to knock down and the candidate should be dropped.
- DGIdb: 14 interactions, 7 approved drugs (cytarabine, daunorubicin liposomal, deferoxamine, dimethyl sulfoxide, halofuginone, sirolimus, tretinoin). **None has a recorded direction (inhibitor/activator) and all come from NCI/CIViC records that are mostly cancer-related or general; they do not show a specific WT1 inhibitor and should not be used as a WT1 perturbation here.** WT1 peptide vaccines (ombipepimut-S, galinpepimut-S) are listed as activating immunotherapies; not relevant. Not recommended as a drug arm.
- Controls: scrambled siRNA / non-targeting gRNA; none of the DGIdb compounds as a positive control. A known-in-literature comparator is not obvious for this case (WT1 is known in epicardial/fibroblast activation after injury, from my recollection, unverified).

**Cell model**
- Primary human cardiac fibroblasts (ideally epicardium-derived/ activated subtype if WT1 is expressed), donors >= 65 y vs 35-45 y, P2-P4, at least 3 donors per group. Simulation fitted on heart tissue from this project's donors.

**Readouts**
- Epigenetic clock (Horvath skin-and-blood; not confirmed in cardiac fibroblasts) and transcriptomic clock; CDKN1A, CDKN2A, SA-beta-gal, SASP; NR4A1/2/3 and ZNF331 as stress-axis readouts.
- Recovery of predicted shift: treated-vs-control RNA-seq against `perturbation_gene_effects_fibroblasts.csv` (WT1, knockout); expected changes are very small, so power is a concern.

**Feasibility**
- Delivery: siRNA or lentiviral CRISPRi is easy in fibroblasts; the main issue is the low baseline expression. Cost: low.
- Expected effect: likely undetectable, given the tiny predicted shifts and q = 0.084 at best.
- Pursue if: WT1 is detectably expressed in aged cardiac fibroblasts and its knockdown shifts the clock and senescence readouts as predicted. Drop if: WT1 is not expressed in culture or nothing moves.

