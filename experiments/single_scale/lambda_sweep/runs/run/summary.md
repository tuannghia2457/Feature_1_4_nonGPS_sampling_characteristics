# Weight ratio at one query scale (1.00 x the EXIF footprint)

Only the 1.00 matrices are used; no value here comes from the 0.80 scale or the 15-scale search. tau_s = 20 px, R = 80 px. Error: estimated image centre to camera GPS. **Default kept: lambda_g = 1, lambda_a = 0.5 (r = 0.5).**

## Rung Sac 1 (48 queries, 275 database vertices)

| Setting | r | <= 5 m | <= 10 m | <= 20 m | <= 50 m | Mean (m) | Median (m) | P90 (m) | Max (m) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| geometry only | 0 | 1 | 15 | 16 | 21 | 179.53 | 125.53 | 441.29 | 601.73 |
| current | 0.5 | 2 | 19 | 22 | 27 | 146.55 | 34.07 | 518.78 | 601.73 |
| equal weights | 1 | 2 | 20 | 23 | 27 | 134.70 | 26.32 | 429.27 | 599.29 |
| swapped weights | 2 | 4 | 22 | 25 | 27 | 152.28 | 17.43 | 493.86 | 599.29 |
| balance, no GPS | 1.198 | 4 | 21 | 25 | 28 | 122.98 | 17.43 | 429.27 | 599.29 |
| best in sample | 1.778 | 4 | 22 | 27 | 29 | 145.64 | 15.62 | 493.86 | 599.29 |
| appearance only | inf | 2 | 16 | 20 | 22 | 138.62 | 72.47 | 411.15 | 555.79 |
| leave-one-out | - | 4 | 21 | 26 | 28 | 149.01 | 16.35 | 493.86 | 599.29 |

- r_bal = median G / median A = 1.1977, from the 1.00 matrices only, no GPS.
- Ratios tied for best in sample: 1.778.
- Leave-one-out choices (r: images): 1.334: 1, 1.778: 47.
- Check at r = 0.5: matches `single_scale/runs/multiple_1.000/rung_sac_1` for every image (largest gap 0.0e+00 m).

## Rung Sac 2 (14 queries, 98 database vertices)

| Setting | r | <= 5 m | <= 10 m | <= 20 m | <= 50 m | Mean (m) | Median (m) | P90 (m) | Max (m) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| geometry only | 0 | 1 | 2 | 8 | 12 | 36.22 | 13.43 | 103.19 | 168.94 |
| current | 0.5 | 1 | 2 | 10 | 12 | 34.39 | 14.03 | 98.67 | 173.38 |
| equal weights | 1 | 0 | 2 | 9 | 13 | 27.65 | 15.64 | 29.30 | 173.38 |
| swapped weights | 2 | 0 | 3 | 11 | 13 | 25.05 | 13.44 | 21.71 | 173.38 |
| balance, no GPS | 2.697 | 0 | 3 | 11 | 13 | 25.05 | 13.44 | 21.71 | 173.38 |
| best in sample | 5.623 | 0 | 4 | 12 | 14 | 14.70 | 12.42 | 21.29 | 33.41 |
| appearance only | inf | 0 | 2 | 6 | 9 | 45.69 | 27.78 | 87.79 | 153.57 |
| leave-one-out | - | 0 | 2 | 11 | 14 | 15.93 | 14.28 | 21.71 | 33.41 |

- r_bal = median G / median A = 2.6965, from the 1.00 matrices only, no GPS.
- Ratios tied for best in sample: 5.623, 7.499, 10.
- Leave-one-out choices (r: images): 1.778: 1, 4.217: 1, 5.623: 12.
- Check at r = 0.5: matches `single_scale/runs/multiple_1.000/rung_sac_2` for every image (largest gap 0.0e+00 m).

## Method and limits

- Selection rule (best in sample and leave-one-out): most images <= 20 m, then <= 10 m, then smallest median, over the ratio grid of `rung_sac_lambda` plus r_bal. The smallest r wins exact ties.
- Best in sample uses the GPS of the images it is scored on, so it is optimistic; leave-one-out is the fairer number.
- Neighbouring images overlap, so the images are not independent.
