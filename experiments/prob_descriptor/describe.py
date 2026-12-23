"""Describe one Rung Sac dataset with the baseline and probabilistic descriptors; GPS is never read here.

Vertices are unchanged: the database vertices of `rung_sac_<n>` and the query CC medoids of
`rung_sac.crop_gallery.describe_image` (same rotation, 15 scale multiples, tau_s and R as
`rung_sac_lambda`). Everything goes to a fresh runs/describe/demo_<n>/run*/; the raw-vertex cache is
copied into this project first, so other projects' caches are only read.
"""

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
import shutil
from time import perf_counter

import numpy as np

from core.common import paper_example_fields, read_json, write_json
from experiments.prob_descriptor import integrals
from experiments.rung_sac.audit_query_support import load_query, read_metadata
from experiments.rung_sac.build_database import create_run, sha256
from experiments.rung_sac.common import load_reference
from experiments.rung_sac.crop_gallery import describe_image
from experiments.rung_sac.exif_calibration import north_up_angle
from experiments.rung_sac.reference_grid import ANALYSIS_GSD_M, read_reference
from experiments.rung_sac.scale_search import MULTIPLES
from experiments.rung_sac_2.scale_search import read_exif
from experiments.rung_sac_lambda.lambda_sweep import SETS

HERE = Path(__file__).resolve().parent


def all_descriptors(centers, rgb, valid, edges, grid):
    """Every variant at the given lower-left pixel centres."""
    sigmas, lengths = grid['center_sigma_px'], grid['correlation_length_px']
    phi, g = paper_example_fields(rgb)
    phi = np.where(valid, phi, 0.0)
    p, model = integrals.crown_probability(rgb, valid)
    nodes = integrals.polar_nodes(np.asarray(edges, dtype=float))
    softened = [integrals.soften((phi, g * phi), s) for s in sigmas]
    phi_mean = np.array([[integrals.mean_sums(f, c, edges, s, nodes) for f, s in zip(softened, sigmas)]
                         for c in centers]).reshape(len(centers), len(sigmas), 2, 64)
    mean, jitter, occupancy = integrals.describe(centers, p, g, edges, sigmas, lengths)
    return dict(phi_mean=phi_mean, mean=mean, jitter=jitter, occupancy=occupancy), model


def one_image(row, yaw, multiple, exif_factor, config, grid, cache, out):
    started = perf_counter()
    name = Path(row['SourceFile']).stem
    info = dict(image=name, multiple=float(multiple), medoids=0, failure=None)
    if (out / f'{name}_{multiple:.3f}.npz').is_file():  # resumed run
        with np.load(out / f'{name}_{multiple:.3f}.npz') as data:
            return info | dict(medoids=len(data['xy']), resumed=True)
    geometry = dict(native_size_wh=[row['File:ImageWidth'], row['File:ImageHeight']],
                    angle_ccw_deg=north_up_angle(yaw), px_per_native_px=float(multiple * exif_factor))
    rgb, valid, _, _ = load_query(row, geometry)
    query = describe_image(rgb, valid, config, cache)
    m = query['medoid']
    if query['failure'] or not m.any():
        return info | dict(failure=query['failure'] or 'no medoid', seconds=perf_counter() - started)
    offsets = np.asarray(query['xy'][m], dtype=float)
    centers = offsets + np.array(valid.shape[::-1]) / 2
    begun = perf_counter()
    arrays, model = all_descriptors(centers, rgb, valid, config['ring_edges_px'], grid)
    base = np.stack([query['W_geom'][m], query['W_app'][m]], axis=1)
    # Going back from centred offsets moves a vertex by ~1e-13 px. When pixel centres lie exactly on a sector
    # edge that is enough to change hard bins, so the baseline keeps the original blocks; ties are recorded.
    change = np.abs(arrays['phi_mean'][:, 0] - base).max((1, 2))
    ties = np.flatnonzero(change > 1e-8)
    if len(ties) > max(1, .1 * len(base)):
        raise ValueError(f'{name}: the s = 0 Phi descriptor differs from core at {len(ties)} vertices')
    arrays['phi_mean'][:, 0] = base
    np.savez(out / f'{name}_{multiple:.3f}.npz', xy=offsets, **arrays)
    return info | dict(medoids=len(centers), hard_bin_ties=[float(change[i]) for i in ties], crown_model=model, descriptor_seconds=perf_counter() - begun,
                       seconds=perf_counter() - started)


def run(key, workers, limit=None, resume=None):
    started = perf_counter()
    grid = read_json(HERE / 'configs/grid.json')
    cfg = SETS[key]
    out = resume.resolve() if resume else create_run(HERE / 'runs/describe' / f'demo_{key}')
    if (out / 'summary.json').exists():
        raise ValueError(f'{out} is already complete')
    (out / 'queries').mkdir(exist_ok=True)
    cache = HERE / 'runs/cache' / f'demo_{key}'
    if not cache.is_dir():
        shutil.copytree(cfg['root'] / 'runs/localization/scale_search/raw_vertices', cache)
    database = cfg['root'] / 'runs/database/run' / f'tau_s_{grid["tau_s_px"]}px_R_{grid["radius_px"]}px'
    (reference, config, _), summary = load_reference(database, grid['tau_s_px'], sha256(cfg['reference']),
                                                     grid['radius_px'])
    metadata = read_metadata(cfg['queries'])
    exif = {row['FileName']: row for row in read_exif(cfg['queries'])}
    width_m = float(np.median([2 * r['RelativeAltitude'] * np.tan(np.radians(r['FOV']) / 2) for r in exif.values()]))
    factor = width_m / ANALYSIS_GSD_M / metadata[0]['File:ImageWidth']
    if limit:
        metadata = metadata[:limit]

    with ProcessPoolExecutor(max_workers=workers) as pool:
        jobs = [pool.submit(one_image, row, exif[Path(row['SourceFile']).name]['FlightYawDegree'], m, factor,
                            config, grid, cache, out / 'queries') for row in metadata for m in MULTIPLES]
        _, rgb, valid = read_reference(cfg['reference'])
        arrays, model = all_descriptors(reference['centers_px'], rgb, valid, config['ring_edges_px'], grid)
        base = np.stack([reference['W_geom'], reference['W_app']], axis=1)
        if not np.allclose(arrays['phi_mean'][:, 0], base, rtol=0, atol=1e-8):
            raise ValueError('The s = 0 Phi descriptor differs from the database')
        _, g = paper_example_fields(rgb)
        np.savez(out / 'reference.npz', centers_px=reference['centers_px'], **arrays)
        print(f'[{key}] reference done, {perf_counter() - started:.0f} s', flush=True)
        rows = []
        for job in as_completed(jobs):
            rows.append(job.result())
            if len(rows) % 60 == 0:
                print(f'[{key}] {len(rows)}/{len(jobs)} images, {perf_counter() - started:.0f} s', flush=True)
    rows.sort(key=lambda r: (r['image'], r['multiple']))
    write_json(out / 'summary.json', dict(
        status='ready', dataset=cfg['name'], database=str(database), grid=grid, reference_grid=summary['grid'],
        reference_model=model, reference_gray=float(g[valid].mean()), images=rows,
        code_sha256={n: sha256(HERE / n) for n in ('integrals.py', 'describe.py')},
        elapsed_seconds=perf_counter() - started))
    print(f'[{key}] done: {out}, {perf_counter() - started:.0f} s', flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--dataset', choices=sorted(SETS), required=True)
    parser.add_argument('--workers', type=int, default=4)
    parser.add_argument('--limit', type=int, help='first N queries only (smoke test)')
    parser.add_argument('--resume', type=Path, help='finish an interrupted run made by the same integrals.py')
    args = parser.parse_args()
    run(args.dataset, args.workers, args.limit, args.resume)
