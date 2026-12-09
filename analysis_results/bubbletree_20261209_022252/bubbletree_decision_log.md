# Bubbletree decision log

Inputs: qc folder `analysis_results/qc_20261209_021504` (all 20 samples status ok). Trees: `/app/analysis/bubbletree_20261209_022345` (60 files, 20 trees).

## Age grouping
- young = age < 55 (n=10), old = age >= 55 (n=10). 55 is the median age (55.5), so the groups are balanced. Ages: young 9-53, old 58-75. Donors at 50 and 53 are close to the line, so the split there is a judgement call.
- Heart: young 6 (3 healthy, 3 diseased), old 7 (3 healthy, 4 diseased). Disease is spread over both groups.
- Brain: young 4 (3 multiple sclerosis, 1 healthy), old 3 (all healthy). Age and disease are almost completely mixed up in brain. Tissue is also a separate factor, since brain and heart differ in chemistry and cell types.
- Each tree is one donor, so `age_group` is the same in every bubble of a tree. Grouping is in `age_groups.csv` and matches `obs['age_group']`.

## Clustering
Leiden (igraph, random_state=0) on the existing graph. Per sample I picked the lowest resolution from 0.2, 0.4, 0.6, 0.8, 1.0, 1.2 that gave 10-16 bubbles and a largest bubble of at most 25% of cells (fallback 0.8). I did this to keep the trees readable.

| sample | age | tissue | disease | age group | resolution | bubbles | largest bubble share | status |
|---|---|---|---|---|---|---|---|---|
| Sample_1931 | 68 | heart | normal | old | 0.8 | 13 | 21% | ok |
| Sample_1932 | 58 | heart | dilated cardiomyopathy | old | 0.6 | 14 | 18% | ok |
| Sample_1933 | 53 | heart | diabetes | young | 0.6 | 11 | 21% | ok |
| Sample_1934 | 62 | heart | diabetes | old | 0.4 | 10 | 24% | ok |
| Sample_1935 | 61 | heart | dilated cardiomyopathy, diabetes | old | 0.4 | 14 | 23% | ok |
| Sample_1936 | 60 | heart | diabetes | old | 0.4 | 10 | 24% | ok |
| Sample_1939 | 27 | heart | diabetes | young | 0.8 | 16 | 20% | ok |
| Sample_1940 | 44 | heart | normal | young | 0.2 | 11 | 22% | ok |
| Sample_1941 | 9 | heart | dilated cardiomyopathy | young | 0.6 | 12 | 15% | ok |
| Sample_1943 | 75 | heart | normal | old | 0.2 | 13 | 22% | ok |
| Sample_1945 | 39 | heart | normal | young | 0.8 | 12 | 22% | ok |
| Sample_1946 | 71 | heart | normal | old | 0.8 | 13 | 19% | ok |
| Sample_1950 | 40 | heart | normal | young | 0.8 | 17 | 15% | ok |
| Sample_3443 | 35 | brain | multiple sclerosis | young | 0.6 | 11 | 17% | ok |
| Sample_3444 | 50 | brain | multiple sclerosis | young | 0.8 | 14 | 20% | ok |
| Sample_3447 | 34 | brain | multiple sclerosis | young | 0.8 | 14 | 19% | ok |
| Sample_3450 | 68 | brain | healthy | old | 0.6 | 15 | 17% | ok |
| Sample_3455 | 64 | brain | healthy | old | 0.8 | 15 | 21% | ok |
| Sample_3458 | 34 | brain | healthy | young | 0.6 | 12 | 21% | ok |
| Sample_3460 | 61 | brain | healthy | old | 0.8 | 14 | 19% | ok |

## Re-runs
- No tree was rebuilt after viewing. I looked at the trees for 1931 (heart) and 3444 (brain), and they looked fine. No sample had one dominant bubble (largest is at most 24%). The smallest bubbles are 14-30 cells (e.g. 1931 has one with 20), and I kept them.
- Before settling the rule I only tried the resolution grid on all samples (clustering only, nothing saved) to see bubble counts.