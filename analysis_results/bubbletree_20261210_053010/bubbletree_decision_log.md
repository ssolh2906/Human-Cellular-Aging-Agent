# Bubbletree decision log (run 20261210_052228)

QC folder used: analysis_results/qc_20261210_052247. Tree folder (run_dir): `/app/analysis/bubbletree_20261210_053023`

## Age grouping
Single age cut: young < 50, old >= 50 (`age_cut`=50). It sits in the largest gap of the pooled donor ages (44 to 50, none between 44 and 50; 20 donors: 8 young, 12 old). Same cut for heart and brain, so tissue is not split by age, but age is confounded with study/tissue and disease:
- Heart: young 5 (2 diseased: age 9 DCM, 27 diabetes; 3 healthy), old 8 (5 diseased, 3 healthy). Only 2 young donors are diseased, and the age-9 donor is far from all others.
- Brain: young 3 (all but 3458 are MS), old 4 (3444 MS, other 3 healthy). MS is mostly in the young group.
- Heart (5' v1, nuclei-like) and brain (3' v2) are different studies, so tissue/batch cannot be separated from age within a tissue. One age group per donor, so the tree composition per sample is 100% one group.

## Samples

| sample | age | tissue | age group | resolution | bubbles | largest bubble (% cells) | status |
|---|---|---|---|---|---|---|---|
| Sample_1931 | 68 | heart | old | 0.5 | 11 | 20.6 | ok |
| Sample_3444 | 50 | brain | old | 0.5 | 11 | 19.8 | ok |
| Sample_1933 | 53 | heart | old | 0.5 | 13 | 25.6 | ok (has tiny bubble, n=10) |
| Sample_1932 | 58 | heart | old | 0.5 | 14 | 32.4 | ok |
| Sample_1934 | 62 | heart | old | 0.5 | 13 | 18.0 | ok (has tiny bubble, n=14) |
| Sample_1935 | 61 | heart | old | 0.5 | 15 | 21.5 | ok |
| Sample_1936 | 60 | heart | old | 0.8 | 14 | 31.4 | ok (re-run at 0.8) |
| Sample_1939 | 27 | heart | young | 0.5 | 14 | 20.0 | ok |
| Sample_1940 | 44 | heart | young | 0.5 | 17 | 21.6 | ok (has tiny bubble, n=11) |
| Sample_1941 | 9 | heart | young | 0.5 | 14 | 20.8 | ok |
| Sample_1943 | 75 | heart | old | 0.5 | 18 | 15.2 | ok |
| Sample_1945 | 39 | heart | young | 0.5 | 11 | 29.4 | ok |
| Sample_1946 | 71 | heart | old | 0.5 | 13 | 19.9 | ok |
| Sample_1950 | 40 | heart | young | 0.5 | 17 | 23.2 | ok (has tiny bubble, n=7) |
| Sample_3443 | 35 | brain | young | 0.5 | 10 | 30.9 | ok |
| Sample_3447 | 34 | brain | young | 0.5 | 13 | 28.2 | ok |
| Sample_3450 | 68 | brain | old | 0.5 | 12 | 32.2 | ok |
| Sample_3455 | 64 | brain | old | 0.5 | 14 | 34.8 | ok |
| Sample_3458 | 34 | brain | young | 0.5 | 12 | 22.8 | ok |
| Sample_3460 | 61 | brain | old | 0.5 | 11 | 39.3 | ok |

## Re-runs
- Default resolution 0.5 (igraph Leiden, random_state=0) gave 10–18 bubbles for all samples.
- Sample_1936 had 46% of cells in one bubble at 0.5; re-ran at 0.8 (largest bubble 31%, 14 bubbles) and rebuilt the tree.
- Sample_1950 (7-cell bubble) and 1940 (11-cell bubble): tiny clusters stay the same at 0.2–1.0, so kept 0.5.
- Plots viewed: 1936 (before/after), 1950, 3460 (brain). Not all trees were viewed individually; sizes/bubble counts were checked in the table.