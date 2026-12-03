# Bubbletree decision log
QC log used: `analysis_results/qc_20261203_111400/qc_decision_log.md` (no samples excluded). run_dir: `C:\Users\heath\Workspace\CS223\Human-Cellular-Aging-Agent\analysis\bubbletree_20261203_112805`

## Age grouping
young = age < 50 (9, 27, 34, 34, 35, 39, 40, 44; n=8); old = age >= 50 (50, 53, 58, 60, 61, 61, 62, 64, 68, 68, 71, 75; n=12). The cut is at the largest gap in the ages (44 to 50); the median is 55.5, but 50 and 53 are too close to split. "Young" is mostly middle-aged (only one child, 9), so this is a coarse split.
Overlap: every donor has one group, so each tree has a single age_group (bubble fractions are 0 or 1; only useful across trees). Tissue: young = 3 brain + 5 heart; old = 4 brain + 8 heart.
Disease overlaps with age: brain young = 2 MS + 1 healthy (3443, 3447 MS; 3458 healthy), brain old = 1 MS (3444) + 3 healthy; heart young = 3 normal, 1 diabetes, 1 DCM; heart old = 3 normal, 3 diabetes, 1 DCM, 1 DCM+diabetes. Old heart donors are more often diseased. Tissue also means different chemistry (heart 10x 5' v1, brain 10x 3' v2) and study, so age is confounded with tissue/study/disease and sex is mixed.

## Samples
| sample | age | tissue | disease | age group | resolution | bubbles | largest bubble (% cells) | status |
|---|---|---|---|---|---|---|---|---|
| 1931 | 68 | heart | normal | old | 0.5 | 11 | 20.6 | ok |
| 1932 | 58 | heart | dilated cardiomyopathy | old | 0.5 | 15 | 24.8 | ok |
| 1933 | 53 | heart | diabetes | old | 0.5 | 11 | 22.9 | ok |
| 1934 | 62 | heart | diabetes | old | 0.5 | 13 | 18.0 | ok |
| 1935 | 61 | heart | dilated cardiomyopathy, diabetes | old | 0.5 | 15 | 18.7 | ok |
| 1936 | 60 | heart | diabetes | old | 0.8 | 14 | 25.7 | ok |
| 1939 | 27 | heart | diabetes | young | 0.5 | 13 | 29.7 | ok |
| 1940 | 44 | heart | normal | young | 0.5 | 14 | 21.6 | ok |
| 1941 | 9 | heart | dilated cardiomyopathy | young | 0.5 | 13 | 26.1 | ok |
| 1943 | 75 | heart | normal | old | 0.5 | 17 | 15.2 | ok |
| 1945 | 39 | heart | normal | young | 0.5 | 12 | 29.4 | ok |
| 1946 | 71 | heart | normal | old | 0.5 | 13 | 35.4 | ok |
| 1950 | 40 | heart | normal | young | 0.5 | 17 | 23.7 | ok |
| 3443 | 35 | brain | multiple sclerosis | young | 0.5 | 10 | 30.0 | ok |
| 3444 | 50 | brain | multiple sclerosis | old | 0.5 | 11 | 30.4 | ok |
| 3447 | 34 | brain | multiple sclerosis | young | 0.5 | 13 | 25.1 | ok |
| 3450 | 68 | brain | healthy | old | 0.5 | 12 | 31.8 | ok |
| 3455 | 64 | brain | healthy | old | 0.5 | 12 | 30.8 | ok |
| 3458 | 34 | brain | healthy | young | 0.5 | 13 | 23.1 | ok |
| 3460 | 61 | brain | healthy | old | 0.5 | 11 | 37.6 | ok |

## Re-runs
- Default resolution 0.5 (Leiden, igraph, random_state=0) for all samples; 9-17 bubbles each.
- 1936 was re-run at 0.8: at 0.5 one bubble held 46% of cells (9 bubbles); at 0.8 it has 14 bubbles, largest 25.7%.
- 1950 (a 7-cell bubble) and 1933 (10-18 cell bubbles) were tested at lower resolution but the smallest bubbles did not go away, so they were left at 0.5.
- Plots viewed: 3444, 3460 (brain), 1936, 1950 (heart). Others not viewed.
- X, layers['counts'] and PCA were not changed; leiden and age_group were written back to each processed file.
