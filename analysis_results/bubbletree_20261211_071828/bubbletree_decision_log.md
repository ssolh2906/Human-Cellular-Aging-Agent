# Bubbletree decision log (brain)

QC folder used: `analysis_results/qc_20261211_071323` (all 7 brain samples ok). Tree folder: `/app/analysis/bubbletree_20261211_071839`.

## Age grouping
Brain only. Cut at 50: young <50 (34, 34, 35), old ≥50 (50, 61, 64, 68). The 35→50 gap is the largest in the donor ages. Caveat: 50 is the youngest 'old' donor, only 15 y above the young group, and groups are small (3 vs 4). Disease overlaps with age: young = 2 MS + 1 healthy; old = 1 MS (age 50) + 3 healthy, so age and MS are partly confounded.

## Samples
| sample | age | tissue | disease | age group | resolution | bubbles | largest bubble | status |
|---|---|---|---|---|---|---|---|---|
| Sample_3443 | 35 | brain | multiple sclerosis | young | 0.5 | 9 | 34% | ok |
| Sample_3444 | 50 | brain | multiple sclerosis | old | 0.5 | 11 | 36% | ok |
| Sample_3447 | 34 | brain | multiple sclerosis | young | 0.5 | 11 | 38% | ok |
| Sample_3450 | 68 | brain | healthy | old | 0.5 | 13 | 32% | ok |
| Sample_3455 | 64 | brain | healthy | old | 0.5 | 14 | 33% | ok |
| Sample_3458 | 34 | brain | healthy | young | 0.5 | 11 | 21% | ok |
| Sample_3460 | 61 | brain | healthy | old | 0.8 | 14 | 19% | ok |

## Re-runs
Tried Leiden resolutions 0.3/0.5/0.8 on all samples before building. Used 0.5 (9–14 bubbles); 3460 uses 0.8 because at 0.5 one bubble held 47% of cells (now 19%). No failed samples. Trees checked visually for 3447 and 3460 only (others only by bubble counts/sizes).