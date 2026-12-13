# Perturbation (CellOracle) decision log - brain
## Inputs
- pseudotime: `analysis_results/pseudotime_20261211_081732` (log read; `excluded_samples.txt` empty, so no donors excluded)
- grn: `analysis_results/grn_20261211_072447` (log read; `hub_tfs.csv`, `regulons_<tag>.csv`)
- Tissue: brain only (7 donors). Age groups as recorded by pseudotime/GRN: young <50 (3443, 3447, 3458), old >=50 (3444, 3450, 3455, 3460). Not reassigned; pseudotime root (Sample_3458) not changed.
- Healthy-only scoring: 1 young healthy donor (3458) vs 3 old healthy (oligodendrocytes: 1 vs 2).
## Method
- CellOracle 0.18.0 (`.venv-celloracle`), fixed `run_celloracle.py`, human promoter base GRN `hg19_gimmemotifsv5_fpr2`. Settings: gene set `hubs_targets` (HVGs + hub TFs + regulon targets), 100 null TFs requested, n_pcs 50, knn_k 30, bagging ridge (alpha 10, 20 bagging runs), 3 propagation steps, seed 0, 8 jobs. Rebuilt HVG counts matched the input (r = 1.0).
- Pre-specified mode: KO if up_with_age, OE if down_with_age. Each TF counted once.
## Cell types
| cell type | cells | genes | donors young/old | hubs | simulated | skipped | null TFs |
|---|---|---|---|---|---|---|---|
| astrocytes | 1512 | 2056 | 2/4 | JUN | 1 | 0 | 65 |
| neurons | 4200 | 2219 | 3/4 | MEF2D, KLF9, GABPA | 3 | 0 | 69 |
| OPC | 1263 | 2374 | 3/4 | JUND, FOS, ATF2, NFIB | 4 | 0 | 79 |
| oligodendrocytes | 2602 | 2052 | 3/3 | FOS, ZBTB7A | 2 | 0 | 58 |
- Not run: phagocytes (SKI): pseudotime skipped it (no root-donor cells, no healthy young donor), so no h5ad. Endothelial and unknown: skipped upstream.
- No failures. All 4 runs exit code 0. No hub was skipped for missing expression, base GRN or old-model links.
- Fewer than 100 null TFs were available in every type (58-79), so the smallest possible p is ~0.013-0.017, not 0.01.
## Results (exploratory; pre-specified mode; reversal cosine, null percentile all/healthy; within-type BH all/healthy)
- neurons: KLF9 OE 0.63 (98.6/98.6; 0.043/0.043), MEF2D OE 0.52 (98.6/98.6), GABPA OE 0.41 (97.1/97.1).
- OPC: ATF2 OE 0.14 (100/98.7; BH 0.025/0.05), FOS OE 0.11 (100/100), NFIB KO 0.06 (86/84), JUND OE 0.02 (89/43).
- oligodendrocytes: FOS OE 0.13 (100/100; BH 0.034), ZBTB7A OE -0.13 (12/3).
- astrocytes: JUN OE 0.11 (88/100; BH all 0.14, healthy 0.015).
- Best-of-both nulls are lower for several (e.g. OPC JUND 56, ATF2 healthy 66, FOS healthy 80; oligodendrocyte FOS 90; astrocyte JUN all 85), so those results depend on the mode choice.
- KO/OE effect correlation is -0.92 to -1.0 everywhere (mirror images, not independent).
## Limitations
- 7 donors, 1 healthy young donor, no age effect survives FDR in earlier stages, and the pseudotime axis does not follow age. MS and age are mixed.
- Direction scores are cosine with the young-old signature that comes from the same donors; they are not significance tests. Empirical p is relative to random TFs in the same model only.
- Hubs were chosen for age-associated activity and their regulon targets are in the gene set, so beating random TFs partly reflects selection. Null TFs are not matched on expression or out-degree. Null pool is small.
- FOS/JUN/JUND/ATF2 are immediate-early genes driven by the single young healthy donor (GRN log); high scores there may reflect donor/stress signal.
- Base GRN is hg19 promoter-only, not brain-specific; linear model; no feedback or protein effects.
- These are computational hypotheses, not validated and not evidence of rejuvenation.
