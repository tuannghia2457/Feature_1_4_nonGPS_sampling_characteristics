# Generalized Voronoi–Integral Descriptors for GNSS-Denied UAV Localization from a Single Aerial Image

Code, aerial images and run logs of the paper. The method finds the position of a UAV without GNSS: it matches the tree crowns in one aerial image against a georeferenced orthomosaic, called *image R*.

[Method](#method) · [Paper to repository](#paper-to-repository) · [Results](#results) · [Data](#data) · [Installation](#installation) · [DenseUAV baseline](#denseuav-baseline) · [Reproducibility](#reproducibility) · [Limitations](#limitations) · [Contact and license](#contact-and-license)

## Method

1. **Crowns.** Otsu's threshold separates the tree canopy from the background. Each crown is replaced by its convex hull.
2. **Vertices.** The hulls are the sites of a generalized Voronoi diagram. Its order-three vertices, the points whose three nearest crowns are equally far away, are the points to describe. Only vertices whose whole descriptor disk lies on valid pixels are used. Vertices closer than τ_s = 20 px form a cluster, and the medoid of each cluster is kept. In image R of Rung Sac 2, vertices inside the river are removed, and points on the river bank that are equally far from their two nearest crowns are added. Image R has 275 vertices for Rung Sac 1 and 98 for Rung Sac 2.
3. **Descriptor.** A disk of radius R = 80 px (16 m on the 0.20 m/px grid) around each vertex is split into 4 rings and 16 sectors. Each of the 64 cells holds two integrals: the occupancy Φ (W_geom) and the product gΦ (W_app). Φ is a clipped excess-green index with values from 0 to 1, and g is the normalized gray level. The descriptor W_geom ⊕ W_app has 128 values.
4. **Matching.** Query vertices are compared with the vertices of image R by the weighted distance D_W² = λ_g ‖ΔW_geom‖² + λ_a ‖ΔW_app‖², with λ_g = 1 and λ_a = 0.5. The closest pair gives the map position of the matched vertex. The position of the image centre follows by subtracting the offset of the query vertex from the centre of the north-up query image. All results below score this image centre.

Each query image is rotated north-up with its compass heading and resampled **once**, to the ground footprint computed from the altitude and field of view in the EXIF data (the median over the flight, multiple 1.00). There is no search over scales. The camera GPS is used only to score the results.

The method is implemented in [`cpp/`](cpp) (Voronoi engine, CGAL), [`python/gvd_uav/`](python/gvd_uav) (segmentation and bindings), [`core/`](core) (clustering, descriptor, matching) and [`experiments/rung_sac/`](experiments/rung_sac) (shared Rung Sac pipeline). The pipeline also imports helper modules from `experiments/algo_1/`, `experiments/hcmut_feature 4/` and `experiments/trials/`. Results under `experiments/` that neither this page nor [LOGS.md](LOGS.md) mentions are not part of the paper.

## Paper to repository

Run every command from the repository root, after the changes listed under [Reproducibility](#reproducibility).

| Item | Script | Command | Result files |
|---|---|---|---|
| Table 1, Ours | [`single_scale/run.py`](experiments/single_scale/run.py) | `python -B -m experiments.single_scale.run` | [Rung Sac 1](experiments/single_scale/runs/multiple_1.000/rung_sac_1/run/evaluation/run/per_query.csv), [Rung Sac 2](experiments/single_scale/runs/multiple_1.000/rung_sac_2/run/evaluation/run/per_query.csv) |
| Table 1, DenseUAV | [`denseUAV/run_stage_b.sh`](experiments/denseUAV/run_stage_b.sh), [`denseUAV/evaluate.py`](experiments/denseUAV/evaluate.py) | see [DenseUAV baseline](#denseuav-baseline) | [Rung Sac 1](experiments/denseUAV/runs/evaluation/run_6/per_query.csv), [Rung Sac 2](experiments/denseUAV/runs/evaluation/run_4/per_query.csv) |
| Table 1, McNemar test | [`paper_outputs/make_paper_outputs.py`](experiments/paper_outputs/make_paper_outputs.py) | `python -B -m experiments.paper_outputs.make_paper_outputs` | [`summary.md`](experiments/paper_outputs/summary.md) |
| Table 2 | [`single_scale/lambda_sweep/sweep.py`](experiments/single_scale/lambda_sweep/sweep.py) | `python -B -m experiments.single_scale.lambda_sweep.sweep` | [`summary.md`](experiments/single_scale/lambda_sweep/runs/run/summary.md), [`sweep_single_scale.csv`](experiments/single_scale/lambda_sweep/runs/run/sweep_single_scale.csv) |
| Figure 1 and the Can Gio example (Section 4.2) | not included | – | The source image and its descriptors are not in this repository. |
| Figure 2 | [`rung_sac/reference_descriptor_regions_figure.py`](experiments/rung_sac/reference_descriptor_regions_figure.py) | `python -B -m experiments.rung_sac.reference_descriptor_regions_figure --database experiments/rung_sac_1/runs/database/run/tau_s_20px_R_80px --reference data/Rung_Sac_1/Rung_Sac_demo.png` | The image is not stored here. Its 275 vertices are in [`candidate_coordinates.csv`](experiments/rung_sac_1/runs/database/run/tau_s_20px_R_80px/candidate_coordinates.csv). The script also prints a title above the figure, which the paper leaves out. |
| Figure 3 | [`paper_outputs/make_paper_outputs.py`](experiments/paper_outputs/make_paper_outputs.py) | `python -B -m experiments.paper_outputs.make_paper_outputs` | [`Figure_3.pdf`](experiments/paper_outputs/Figure_3.pdf), [`Figure_3.png`](experiments/paper_outputs/Figure_3.png) |

## Results

Errors are distances to the camera GPS. They are measured from the estimated image centre for our method and from the centre of the top-ranked tile for DenseUAV.

**R@1** counts a query as correct when the centre of its top-ranked tile is at most 15 m from the camera GPS. The tiles lie on a 10 m grid over image R, 760 for Rung Sac 1 and 194 for Rung Sac 2. For our method, the top-ranked tile is the one nearest to the estimated image centre.

**Table 1.** Localization at one query scale (multiple 1.00). Brackets give the Wilson 95 % interval.

| Data set | Method | ≤ 10 m | ≤ 20 m | ≤ 50 m | Median (m) | Max (m) | R@1 |
|---|---|---:|---:|---:|---:|---:|---:|
| Rung Sac 1 | Ours | 19/48 | 22/48 | 27/48 | 34.07 | 601.73 | 20/48 [29, 56] % |
| Rung Sac 1 | DenseUAV | 6/48 | 11/48 | 15/48 | 164.74 | 506.50 | 9/48 [10, 32] % |
| Rung Sac 2 | Ours | 2/14 | 10/14 | 12/14 | 14.03 | 173.38 | 7/14 [27, 73] % |
| Rung Sac 2 | DenseUAV | 4/14 | 8/14 | 13/14 | 16.23 | 86.68 | 6/14 [21, 67] % |

- The McNemar test on R@1 gives mid-p = 0.0075 on Rung Sac 1 and 0.7266 on Rung Sac 2, so the two methods differ significantly only on Rung Sac 1.
- The DenseUAV rows use a model fine-tuned on the other Rung Sac set. Without fine-tuning, its R@1 is 4.2 % on Rung Sac 1 and 28.6 % on Rung Sac 2, against 83.48 % on DenseUAV's own test set ([log](experiments/denseUAV/runs/logs/denseuav_test_baseline.log)).

**Table 2.** Effect of the weight ratio r = λ_a / λ_g on our method, at the same query scale.

| r | Rung Sac 1, ≤ 20 m | Rung Sac 1, median (m) | Rung Sac 2, ≤ 20 m | Rung Sac 2, median (m) |
|---|---:|---:|---:|---:|
| 0 (W_geom only) | 16/48 | 125.53 | 8/14 | 13.43 |
| 0.5 (used in Table 1) | 22/48 | 34.07 | 10/14 | 14.03 |
| 1 | 23/48 | 26.32 | 9/14 | 15.64 |
| 2 | 25/48 | 17.43 | 11/14 | 13.44 |
| ∞ (W_app only) | 20/48 | 72.47 | 6/14 | 27.78 |

## Data

```
data/
├── Rung_Sac_1/
│   ├── Rung_Sac_demo.png      image R, georeferenced orthomosaic (345 MB, Git LFS)
│   └── Rung_Sac_Demo_1/       48 query images, DJI_0282.JPG to DJI_0329.JPG
└── Rung_Sac_2/
    ├── Rung_Sac_demo_2.png    image R, georeferenced orthomosaic (92 MB, Git LFS)
    └── Rung_Sac_Demo_2/       14 query images, DJI_0027.JPG to DJI_0040.JPG
```

- The two images R are stored with [Git LFS](https://git-lfs.com). Run `git lfs install` before you clone; without it, the two PNG files are only small text pointers.
- The query images keep their original EXIF and XMP metadata. Our method needs the compass heading, altitude and field of view, and its GPS tags are read only for scoring. The DenseUAV fine-tuning uses the GPS tags of its training set as labels.
- All images were taken by Assoc. Prof. Ngo Khanh Hieu.

## Installation

The package needs Python (3.12 for the saved runs), a C++17 compiler, CMake 3.20 or newer, CGAL, and ExifTool on the `PATH`.

**Linux (Ubuntu or Debian)**, from the repository root:

```bash
bash experiments/rung_sac/workspace/setup.sh
. .venv/bin/activate
```

The script installs the compiler, CMake, CGAL and ExifTool with `apt`, creates `.venv`, installs `requirements.txt`, and builds and checks the package.

**Windows:** install the C++ tools of Visual Studio, and CGAL with vcpkg (`vcpkg install cgal:x64-windows-static-md`). Then run in an "x64 Native Tools Command Prompt":

```bat
py -3.12 -m venv .venv
.venv\Scripts\activate
pip install -r requirements.txt
pip install -e . -Ccmake.define.CMAKE_TOOLCHAIN_FILE=<vcpkg>/scripts/buildsystems/vcpkg.cmake -Ccmake.define.VCPKG_TARGET_TRIPLET=x64-windows-static-md
```

Versions recorded on 2026-11-22 on the machine of the runs: Python 3.12.15, CGAL 5.6.1, pybind11 3.1.0, NumPy 2.5.3, SciPy 1.18.1, scikit-image 0.26.0, Shapely 2.1.2, Pillow 12.3.0, Matplotlib 3.11.2, ExifTool 13.64.

## DenseUAV baseline

[DenseUAV](https://github.com/Dmmm1997/DenseUAV) (Dai et al., IEEE TIP 2024) localizes a UAV image by retrieving the most similar satellite tile. We found no usable released checkpoint, so we trained the model with the default settings of the DenseUAV repository and then fine-tuned it on Rung Sac.

| Step | Data | Settings |
|---|---|---|
| Training | DenseUAV training split, 2,256 classes | ViT-S with 224 × 224 input, SingleBranch head, average pooling; cross-entropy, weighted soft triplet and KL losses; 120 epochs, batch 16, learning rate 0.01 |
| Fine-tuning, tested on Rung Sac 2 | Rung Sac 1, 48 classes | 120 epochs, batch 16, learning rate 0.001 |
| Fine-tuning, tested on Rung Sac 1 | Rung Sac 2, 14 classes | 120 epochs, batch 7, learning rate 0.001 |

```bash
bash experiments/denseUAV/run_train.sh baseline
python -B -m experiments.denseUAV.export_dataset
python -B -m experiments.denseUAV.export_dataset --config experiments/denseUAV/configs/export_reverse.json
bash experiments/denseUAV/run_stage_b.sh baseline
```

The runs used Python 3.10.12, PyTorch 2.1.2 (CUDA 11.8), torchvision 0.16.2 and timm 0.6.13. The DenseUAV code and the trained checkpoints are not included in this repository.

## Reproducibility

All numbers on this page come from saved runs. Nothing was rerun for this release. [LOGS.md](LOGS.md) lists every run with its date, script, content and status; runs marked "not used in the paper" there, such as the search over 15 scales, are earlier experiments.

| Result | Date of the runs |
|---|---|
| Table 1, Ours | 2026-12-11 |
| Table 1, DenseUAV, and the zero-shot R@1 | 2026-11-21 |
| Table 2 | 2026-12-23 |
| Figure 3 and the McNemar test | 2026-12-23 |

**Paths to change.** The scripts still contain absolute paths under `/workspace/`. To use the images in `data/`, change:

| File | Variable | New value |
|---|---|---|
| `experiments/single_scale/run.py` | `DATA` | the `data/` folder |
| `experiments/single_scale/lambda_sweep/sweep.py` | `DATA` | the `data/` folder |
| `experiments/rung_sac_lambda/lambda_sweep.py` | `DATASETS` | the `data/` folder |
| `experiments/denseUAV/configs/export.json`, `export_reverse.json` | `queries` and `reference`, under both `train` and `test` | the matching folder and PNG file in `data/` |
| `experiments/denseUAV/run_*.sh` | `REPO`, `DENSE`, `TMPDIR`, `HF_HOME`, `TORCH_HOME`, and the paths of the DenseUAV Python and of `activate.sh` | your clone, your DenseUAV folder, a temporary folder and your environments |
| `experiments/rung_sac_1/run_scale_search.sh` (15-scale search, not used in the paper) | `REPO`, `DATA`, `TMPDIR`, and the path of `activate.sh` | your clone, `data/Rung_Sac_1`, a temporary folder and your environment |

`make_paper_outputs.py` has no path of its own. It follows the absolute `dataset` and `source` paths stored in `experiments/denseUAV/runs/evaluation/run_4/metrics.json` and `run_6/metrics.json`.

**Files to rebuild.** The `.npz` arrays are not in the repository. These commands rebuild the reference descriptors (needed for Table 1) and the distance matrices (needed for Table 2):

```bash
python -B -m experiments.rung_sac_1.build_database --reference data/Rung_Sac_1/Rung_Sac_demo.png
python -B -m experiments.rung_sac_2.build_database --reference data/Rung_Sac_2/Rung_Sac_demo_2.png
python -B -m experiments.rung_sac_lambda.lambda_sweep --dataset 1
python -B -m experiments.rung_sac_lambda.lambda_sweep --dataset 2
```

The scripts do not overwrite a saved run: they write to `run_2` or stop, while later steps read the folder `run`. Move the saved folder aside before you rerun a step.

## Limitations

- **Image scale.** The descriptor is not scale-invariant and each query is resampled only once, so an error in the EXIF footprint directly reduces accuracy.
- **Compass.** The method needs the heading of the UAV to rotate the query north-up.
- **One flight per set.** Each data set comes from a single flight.
- **Origin of image R.** Image R was most likely stitched from the same flight as its queries, so the results do not show the accuracy on an independent flight.

## Contact and license

Prof. Phan Thanh An (thanhan@hcmut.edu.vn) and Tran Tuan Nghia (nghia.tran2457@hcmut.edu.vn or tuannghia.tran@student.uts.edu.au), Institute of Mathematical and Computational Sciences (IMACS).

The code is released under the MIT License, see [LICENSE](LICENSE).
