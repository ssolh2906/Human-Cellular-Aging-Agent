# Bubbletree decision log (heart)
QC folder used: analysis_results/qc_20261211_084749. Tree folder: /app/analysis/bubbletree_20261211_085335

## Age grouping
Heart only. Cut at 53: young < 53 (ages 9, 27, 39, 40, 44; n=5), old ≥ 53 (53–75; n=8). The cut sits in the widest gap in the middle of the age range (44 to 53), which leaves 5 vs 8 donors.
Overlap with disease: all 6 healthy donors are 39–44 (young) or 68–75 (old), but 6 of 7 diseased donors are old except two young ones (9 y DCM, 27 y diabetes). Old is mostly diabetes/DCM, so age and disease are partly confounded. Sex is mixed in both groups. All samples are one chemistry (10x 5' v1).

## Samples (Leiden, random_state=0, igraph)
| sample | age | tissue | age group | resolution | bubbles | largest bubble | status |
|---|---|---|---|---|---|---|---|
| Sample_1931 | 68 | heart | old | 0.5 | 10 | 21% | ok |
| Sample_1932 | 58 | heart | old | 0.5 | 13 | 32% | ok |
| Sample_1933 | 53 | heart | old | 0.5 | 11 | 33% | ok |
| Sample_1934 | 62 | heart | old | 0.5 | 12 | 18% | ok |
| Sample_1935 | 61 | heart | old | 0.5 | 14 | 23% | ok |
| Sample_1936 | 60 | heart | old | 0.5 | 10 | 28% | ok |
| Sample_1939 | 27 | heart | young | 0.5 | 12 | 30% | ok |
| Sample_1940 | 44 | heart | young | 0.5 | 12 | 22% | ok |
| Sample_1941 | 9 | heart | young | 0.5 | 12 | 26% | ok |
| Sample_1943 | 75 | heart | old | 0.5 | 16 | 17% | ok |
| Sample_1945 | 39 | heart | young | 0.5 | 11 | 29% | ok |
| Sample_1946 | 71 | heart | old | 0.5 | 11 | 29% | ok |
| Sample_1950 | 40 | heart | young | 0.5 | 15 | 26% | ok |

## Re-runs
None. Resolution 0.5 was tried against 0.3 and 1.0 on Sample_1933 (7 / 11 / 15 clusters) and 0.5 kept for all. Every sample has 10–16 bubbles and the largest holds 17–33% of cells. Plots viewed for 1933, 1939, 1943: look fine. Several tiny bubbles (10–30 cells) exist in some samples.
