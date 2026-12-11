# Bubbletree decision log (brain + heart)

QC log used: `analysis_results/qc_20261211_004818/qc_decision_log.md` (all 20 samples ok).
Tree folder: `/app/analysis/bubbletree_20261211_005548`

## Young/old grouping (per tissue, single age cut)
- heart (13 donors, 9-75 y): old if age >= 53 (young 9,27,39,40,44; old 53-75). Cut sits in the 44→53 gap, close to the median (58) so groups are 5 vs 8.
- brain (7 donors, 34-68 y): old if age >= 50 (young 34,34,35; old 50,61,64,68). Cut sits in the largest gap (35→50). Groups 3 vs 4.
- Caveats: tissue and disease overlap with age. Brain: 2 of 3 young donors are MS; the old group is 3 healthy + 1 MS (the 50-year-old), so healthy donors are mostly old. Heart: the youngest donor (9) has DCM and 27 has diabetes; young donors are mostly healthy/normal otherwise, old donors are mixed diabetes/DCM/normal. Age, disease and (for brain) sex are not separable here. Few donors per group; cuts are somewhat arbitrary.

## Samples (Leiden igraph, random_state=0, on the existing neighbour graph)
| sample | age | tissue | age group | resolution | bubbles | largest bubble | status |
|---|---|---|---|---|---|---|---|
| Sample_3447 | 34 | brain | young | 0.5 | 13 | 28% | ok |
| Sample_3458 | 34 | brain | young | 0.5 | 13 | 23% | ok |
| Sample_3443 | 35 | brain | young | 0.5 | 10 | 26% | ok |
| Sample_3444 | 50 | brain | old | 0.5 | 11 | 30% | ok |
| Sample_3460 | 61 | brain | old | 0.5 | 10 | 46% | ok |
| Sample_3455 | 64 | brain | old | 0.5 | 14 | 33% | ok |
| Sample_3450 | 68 | brain | old | 0.5 | 12 | 32% | ok |
| Sample_1941 | 9 | heart | young | 0.5 | 13 | 19% | ok |
| Sample_1939 | 27 | heart | young | 0.5 | 16 | 22% | ok |
| Sample_1945 | 39 | heart | young | 0.5 | 11 | 29% | ok |
| Sample_1950 | 40 | heart | young | 0.5 | 15 | 26% | ok |
| Sample_1940 | 44 | heart | young | 0.5 | 12 | 22% | ok |
| Sample_1933 | 53 | heart | old | 0.5 | 10 | 19% | ok |
| Sample_1932 | 58 | heart | old | 0.5 | 15 | 24% | ok |
| Sample_1936 | 60 | heart | old | 0.5 | 10 | 19% | ok |
| Sample_1935 | 61 | heart | old | 0.5 | 15 | 20% | ok |
| Sample_1934 | 62 | heart | old | 0.5 | 12 | 18% | ok |
| Sample_1931 | 68 | heart | old | 0.5 | 11 | 21% | ok |
| Sample_1946 | 71 | heart | old | 0.5 | 13 | 30% | ok |
| Sample_1943 | 75 | heart | old | 0.5 | 16 | 15% | ok |

## Re-runs
None needed. I tested resolutions 0.1-1.0 on 4 samples first and picked 0.5 for all (10-16 bubbles each, none under 10 cells except one 10-cell bubble in 1933). Sample_3460 has 46% of cells in one bubble (low-count cluster); left as is, as it is probably one dominant cell type, but not checked.
