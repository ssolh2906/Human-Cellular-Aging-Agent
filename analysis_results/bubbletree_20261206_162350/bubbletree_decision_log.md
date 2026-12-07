# Bubbletree decision log
QC log used: analysis_results/qc_20261206_161653 (no excluded samples). Trees: `/home/heatherho/projects/Human-Cellular-Aging-Agent/analysis/bubbletree_20261206_162410`

## Age groups
young = age < 55 (n=10, ages 9-53), old = age >= 55 (n=10, ages 58-75). This is a median split (median 55.5) and falls in the gap between 53 and 58, so no donor sits near the cut.
Overlap with other factors (strong, cannot be separated here):
- Tissue: heart has 6 young / 7 old; brain has 4 young / 3 old.
- Disease: brain old donors (3450, 3455, 3460) are all healthy, while 3 of 4 young brain donors have multiple sclerosis. Heart: 6 normal hearts split 3 young / 3 old; diabetes/DCM hearts are in both groups, but young diseased hearts are only 1933, 1939, 1941 (3 of 6 young) vs 4 of 7 old.
- Study/chemistry also differ by tissue (heart 10x 5' v1, brain 10x 3' v2).

## Samples
Leiden: igraph flavour, random_state=0, n_iterations=2, on the existing neighbor graph. Default resolution 0.5.

| sample | age | tissue | disease | age group | res | bubbles | largest bubble | status |
|---|---|---|---|---|---|---|---|---|
| 1931 | 68 | heart | normal | old | 0.5 | 10 | 21% | ok |
| 1932 | 58 | heart | dilated cardiomyopathy | old | 0.5 | 15 | 29% | ok |
| 1933 | 53 | heart | diabetes | young | 0.5 | 12 | 22% | ok |
| 1934 | 62 | heart | diabetes | old | 0.5 | 13 | 18% | ok |
| 1935 | 61 | heart | dilated cardiomyopathy, diabetes | old | 0.5 | 14 | 23% | ok |
| 1936 | 60 | heart | diabetes | old | 0.8 | 14 | 24% | ok |
| 1939 | 27 | heart | diabetes | young | 0.5 | 14 | 26% | ok |
| 1940 | 44 | heart | normal | young | 0.5 | 15 | 22% | ok |
| 1941 | 9 | heart | dilated cardiomyopathy | young | 0.5 | 14 | 20% | ok |
| 1943 | 75 | heart | normal | old | 0.5 | 17 | 15% | ok |
| 1945 | 39 | heart | normal | young | 0.5 | 11 | 29% | ok |
| 1946 | 71 | heart | normal | old | 0.5 | 12 | 22% | ok |
| 1950 | 40 | heart | normal | young | 0.5 | 17 | 24% | ok |
| 3443 | 35 | brain | multiple sclerosis | young | 0.5 | 10 | 28% | ok |
| 3444 | 50 | brain | multiple sclerosis | young | 0.5 | 11 | 21% | ok |
| 3447 | 34 | brain | multiple sclerosis | young | 0.5 | 11 | 25% | ok |
| 3450 | 68 | brain | healthy | old | 0.5 | 13 | 16% | ok |
| 3455 | 64 | brain | healthy | old | 0.5 | 14 | 15% | ok |
| 3458 | 34 | brain | healthy | young | 0.5 | 14 | 17% | ok |
| 3460 | 61 | brain | healthy | old | 0.5 | 10 | 34% | ok |

## Re-runs
- Resolution test on 3444, 1931, 1933, 1939 (0.3-1.0) to choose 0.5 as the default (about 10-17 bubbles).
- 1936: at 0.5 one bubble held 46% of cells (9 bubbles); re-run at 0.8 gave 14 bubbles, largest 24%.
- Small bubbles (<20 cells) remain in 1933, 1935, 1940, 1943, 1950 (smallest, 7 cells), 3443, 3458, 3460; kept as is.
- X, layers['counts'] and PCA were not changed; only obs['leiden'] and obs['age_group'] were added to each processed file.
