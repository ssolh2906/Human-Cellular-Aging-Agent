# Bubbletree decision log

## Age grouping (per tissue, single age cut; age ≥ cut = old)

- **Brain (7 donors, ages 34–68): cut 50** → young 34, 34, 35 (n=3); old 50, 61, 64, 68 (n=4). Largest age gap (35→50).
- **Heart (13 donors, ages 9–75): cut 53** → young 9, 27, 39, 40, 44 (n=5); old 53–75 (n=8). Gap 44→53, keeps both groups reasonably sized (the biggest gap, 9→27, would leave 1 young donor).
- Age and disease overlap: brain young = 2/3 multiple sclerosis, old = 1/4 MS (rest healthy). Heart young = 2/5 diseased (1 diabetes, 1 DCM), old = 5/8 diseased (diabetes, DCM). Age group is partly confounded with disease; tissues were never pooled.
- Saved in `age_groups.csv`. Trees in `/app/analysis/bubbletree_20261212_003744`. QC folder used: `analysis_results/qc_20261212_003019` (no samples excluded).

## Samples

| sample | age | tissue | age group | resolution | bubbles | largest bubble | status |
|---|---|---|---|---|---|---|---|
| Sample_3447 | 34 | brain | young | 0.6 | 13 | 26% | ok |
| Sample_3458 | 34 | brain | young | 0.4 | 11 | 23% | ok |
| Sample_3443 | 35 | brain | young | 0.4 | 8 | 27% | ok |
| Sample_3444 | 50 | brain | old | 0.6 | 10 | 28% | ok |
| Sample_3460 | 61 | brain | old | 0.6 | 11 | 30% | ok |
| Sample_3455 | 64 | brain | old | 0.6 | 13 | 23% | ok |
| Sample_3450 | 68 | brain | old | 0.4 | 11 | 32% | ok |
| Sample_1941 | 9 | heart | young | 0.4 | 9 | 26% | ok |
| Sample_1939 | 27 | heart | young | 0.4 | 11 | 30% | ok |
| Sample_1945 | 39 | heart | young | 0.4 | 11 | 29% | ok |
| Sample_1950 | 40 | heart | young | 0.4 | 14 | 26% | ok |
| Sample_1940 | 44 | heart | young | 0.4 | 11 | 22% | ok |
| Sample_1933 | 53 | heart | old | 0.4 | 10 | 30% | ok |
| Sample_1932 | 58 | heart | old | 0.4 | 13 | 32% | ok |
| Sample_1936 | 60 | heart | old | 0.4 | 11 | 28% | ok |
| Sample_1935 | 61 | heart | old | 0.4 | 11 | 22% | ok |
| Sample_1934 | 62 | heart | old | 0.4 | 10 | 24% | ok |
| Sample_1931 | 68 | heart | old | 0.4 | 9 | 21% | ok |
| Sample_1946 | 71 | heart | old | 0.6 | 12 | 23% | ok |
| Sample_1943 | 75 | heart | old | 0.4 | 15 | 17% | ok |

## Re-runs

- No rebuild after viewing. Resolution was picked per sample automatically: first of 0.4, 0.6, 0.8, 1.0 giving 8–16 clusters with largest ≤35% of cells (0.4 for most, 0.6 for 3444, 3447, 3455, 3460, 1946).
- Tree plots viewed: 3444, 3447 (brain), 1933, 1943 (heart). Small clusters (1933 C9 = 10 cells; several of 20–60 cells) are kept as is.