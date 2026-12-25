# DenseUAV with a 15-scale gallery vs Feature 4 scale search

## rung_sac_2

14 queries, 2998 tiles (15 multiples). Correct tile: centre within 15 m of the GPS.

| Method | R@1 | R@1 (%) | Wilson 95 % (%) | <= 10 m | <= 20 m | <= 50 m | Median (m) | Max (m) |
|---|---:|---:|---|---:|---:|---:|---:|---:|
| DenseUAV multi-scale (top-1 tile centre) | 5/14 | 35.7 | 16.3 - 61.2 | 4/14 | 7/14 | 13/14 | 19.53 | 101.63 |
| Feature 4 scale search (same gallery) | 13/14 | 92.9 | 68.5 - 98.7 | | | | | |

McNemar on R@1: only DenseUAV correct 0, only Feature 4 correct 8, two-sided mid-p = 0.00391.

Chosen multiple of the top-1 tile: 0.725 (1), 0.800 (1), 0.900 (1), 0.925 (1), 1.000 (10).

DenseUAV inference (test.py, GPU): Test complete in 0m 25s.

## rung_sac_1

48 queries, 11200 tiles (15 multiples). Correct tile: centre within 15 m of the GPS.

| Method | R@1 | R@1 (%) | Wilson 95 % (%) | <= 10 m | <= 20 m | <= 50 m | Median (m) | Max (m) |
|---|---:|---:|---|---:|---:|---:|---:|---:|
| DenseUAV multi-scale (top-1 tile centre) | 16/48 | 33.3 | 21.7 - 47.5 | 13/48 | 20/48 | 24/48 | 56.27 | 560.86 |
| Feature 4 scale search (same gallery) | 46/48 | 95.8 | 86.0 - 98.8 | | | | | |

McNemar on R@1: only DenseUAV correct 0, only Feature 4 correct 30, two-sided mid-p = 9.31e-10.

Chosen multiple of the top-1 tile: 0.650 (2), 0.700 (1), 0.725 (2), 0.775 (2), 0.800 (8), 0.825 (14), 0.850 (12), 0.875 (5), 0.900 (2).

DenseUAV inference (test.py, GPU): Test complete in 2m 29s.
