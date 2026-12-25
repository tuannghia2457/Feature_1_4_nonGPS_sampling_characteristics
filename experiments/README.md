# Experiments

Run every command from the repository root. The [main README](../README.md) explains the installation and the data paths, and [LOGS.md](../LOGS.md) lists every saved run with its status.

## Used in the paper

| Folder | Content | Paper |
|---|---|---|
| [`single_scale/`](single_scale) | Localization of all queries at the EXIF scale, and the weight sweep in [`lambda_sweep/`](single_scale/lambda_sweep) | Table 1, Table 2 |
| [`denseUAV/`](denseUAV/README.md) | DenseUAV baseline: data export, training, fine-tuning, evaluation | Table 1, Figure 3 |
| [`paper_outputs/`](paper_outputs) | McNemar test, Figure 3, check of Table 1 | Table 1, Figure 3 |
| [`rung_sac_1/`](rung_sac_1/README.md) | Reference database of Rung Sac 1 (275 vertices) | Tables 1 and 2, Figure 2 |
| [`rung_sac_2/`](rung_sac_2/README.md) | Reference database of Rung Sac 2 (98 vertices, river handling) | Tables 1 and 2 |
| [`rung_sac/`](rung_sac/README.md) | Code shared by the folders above: map grid, database, query description, matching | all |

## Support files

| Folder | Content |
|---|---|
| [`rung_sac_lambda/`](rung_sac_lambda/README.md) | Earlier weight sweep; `single_scale/lambda_sweep/` reuses its code |
| `algo_1/configs/` | Default settings of the command-line tools in [`core/`](../core/README.md) |
| `trials/overlap_resolution/` | Geometry loading used by `core/filter.py` and `core/run_candidates.py` |

`rung_sac/old_otsu/`, `rung_sac/old_pipeline/` and the 15-scale searches in `rung_sac_1/` and `rung_sac_2/` are earlier work and are not part of the paper.

## Tests

```bash
python -B -m pytest tests core/tests experiments/rung_sac/tests experiments/denseUAV/tests experiments/single_scale/lambda_sweep/tests
```

`run_tests.py` runs the same suite with the Windows environment `.venv312` and saves its log under `experiments/regression/runs/`.
