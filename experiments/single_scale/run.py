"""Feature 4 at one scale (1.00 x the EXIF footprint) on Rung Sac demo 1 and demo 2, no GPS at inference.

Same method and settings as the scale search (`rung_sac.scale_search.search_one`): each query is rotated
north-up by 360 - its own FlightYawDegree, resampled at ONE multiple (default 1.00) of the EXIF footprint,
and its CC medoid descriptors are compared with the image R database (tau_s = 20 px, R = 80 px,
lambda_g = 1, lambda_a = 0.5) with D_W. Only the multiple list differs from the scale search.

`infer` keeps, per query, the full D_W matrix reduced per reference candidate (smallest D_W over the
query medoids and the query vertex that gives it), times every query (load + describe + match) with a
fresh raw-vertex cache and 8 worker processes, and freezes everything with SHA-256 before any GPS is read.

`evaluate` then reads the camera GPS and writes one row per query:
- estimated image centre (chosen pair) and its error to the GPS (m); matched vertex and its error;
- D_W of the chosen pair;
- rank of the first correct tile: reference candidates sorted by their smallest D_W, each mapped to the
  tile nearest to its estimated centre on the DenseUAV 10 m gallery grid, duplicates removed; a tile is
  correct within 15 m of the GPS (as `denseUAV.evaluate`). The same rank with each candidate mapped by its
  own vertex position is also given.
"""

import argparse
from concurrent.futures import ProcessPoolExecutor
import json
import os
from pathlib import Path
import subprocess
from time import perf_counter

import numpy as np

from core.common import read_json, write_json
from experiments.rung_sac.audit_query_support import load_query, read_metadata
from experiments.rung_sac.build_database import create_run, sha256
from experiments.rung_sac.common import LAMBDA_A, LAMBDA_G, gps_positions, load_reference, read_csv, write_csv
from experiments.rung_sac.crop_gallery import describe_image
from experiments.rung_sac.crop_retrieval import distances
from experiments.rung_sac.exif_calibration import north_up_angle
from experiments.rung_sac.reference_grid import ANALYSIS_GSD_M, ReferenceGrid
from experiments.rung_sac.vertex_localization import to_work
from experiments.rung_sac_2.scale_search import read_exif

HERE = Path(__file__).resolve().parent
EXP = HERE.parent
DATA = Path('/workspace/Feature4/Dataset')
DATASETS = {
    'rung_sac_1': dict(queries=DATA / 'Rung_Sac_1/Rung_Sac_Demo_1', reference=DATA / 'Rung_Sac_1/Rung_Sac_demo.png',
                       database=EXP / 'rung_sac_1/runs/database/run/tau_s_20px_R_80px', vertices=275, queries_n=48,
                       gallery=EXP / 'denseUAV/runs/dataset/demo2_to_demo1/run'),
    'rung_sac_2': dict(queries=DATA / 'Rung_Sac_2/Rung_Sac_Demo_2', reference=DATA / 'Rung_Sac_2/Rung_Sac_demo_2.png',
                       database=EXP / 'rung_sac_2/runs/database/run/tau_s_20px_R_80px', vertices=98, queries_n=14,
                       gallery=EXP / 'denseUAV/runs/dataset/run_2'),
}
TAU, RADIUS, WORKERS = 20, 80, 8
CORRECT_RADIUS_M = 15.0  # as experiments/denseUAV/evaluate.py


def one_query(row, yaw, factor, reference, config, cache_root):
    """Inference of one query at one multiple; returns the result and its wall seconds."""
    started = perf_counter()
    image = Path(row['SourceFile']).name
    geometry = dict(native_size_wh=[row['File:ImageWidth'], row['File:ImageHeight']],
                    angle_ccw_deg=north_up_angle(yaw), px_per_native_px=float(factor))
    rgb, valid, _, _ = load_query(row, geometry)
    t_load = perf_counter()
    query = describe_image(rgb, valid, config, cache_root)
    t_describe = perf_counter()
    out = dict(image=image, failure=query['failure'] or '', medoids=int(query['medoid'].sum()))
    per_ref = []
    if out['medoids']:
        d = distances({key: query[key][query['medoid']] for key in ('W_geom', 'W_app')}, reference, config)
        xy = query['xy'][query['medoid']]
        q_best = d.argmin(axis=0)  # best query medoid for every reference candidate
        per_ref = [dict(image=image, reference=int(r), distance=float(d[q_best[r], r]),
                        offset_x_px=float(xy[q_best[r]][0]), offset_y_px=float(xy[q_best[r]][1]))
                   for r in range(d.shape[1])]
        q, r = np.unravel_index(d.argmin(), d.shape)
        out.update(distance=float(d[q, r]), reference=int(r), offset_x_px=float(xy[q][0]), offset_y_px=float(xy[q][1]))
    t_end = perf_counter()
    out.update(seconds_total=t_end - started, seconds_load=t_load - started,
               seconds_describe=t_describe - t_load, seconds_match=t_end - t_describe)
    return out, per_ref


def infer(name, ds, multiple, root, yaw_mode='per_image'):
    started = perf_counter()
    image_hash = sha256(ds['reference'])
    (reference, config, _), summary = load_reference(ds['database'], TAU, image_hash, RADIUS)
    if len(reference['centers_px']) != ds['vertices']:
        raise ValueError(f'{name}: expected {ds["vertices"]} database vertices')
    metadata = read_metadata(ds['queries'])
    exif = {row['FileName']: row for row in read_exif(ds['queries'])}
    names = [Path(row['SourceFile']).name for row in metadata]
    if len(names) != ds['queries_n'] or set(names) != set(exif):
        raise ValueError(f'{name}: expected {ds["queries_n"]} queries in both metadata reads')
    width = metadata[0]['File:ImageWidth']
    exif_width_m = float(np.median([2 * r['RelativeAltitude'] * np.tan(np.radians(r['FOV']) / 2) for r in exif.values()]))
    exif_factor = exif_width_m / ANALYSIS_GSD_M / width
    run = create_run(root / name)
    cache = run / 'raw_vertices_cache'  # fresh, so every query pays the full canopy + GVD cost
    n = len(metadata)
    pool_started = perf_counter()
    yaws = [exif[k]['FlightYawDegree'] for k in names]
    if yaw_mode == 'median':  # one shared rotation, as rung_sac.exif_calibration (the 16/48 table row)
        yaws = [float(np.median(yaws))] * n
    with ProcessPoolExecutor(max_workers=WORKERS) as pool:
        found = list(pool.map(one_query, metadata, yaws,
                              [multiple * exif_factor] * n, [reference] * n, [config] * n, [cache] * n))
    pool_seconds = perf_counter() - pool_started
    inference = run / 'inference'
    inference.mkdir()
    rows = [dict(r, multiple=multiple) for r, _ in found]
    write_csv(inference / 'per_query.csv', rows, sorted({k for r in rows for k in r}, key=lambda k: (k != 'image', k)))
    per_ref = [r for _, refs in found for r in refs]
    write_csv(inference / 'per_reference.csv', per_ref, list(per_ref[0]))
    write_json(inference / 'config.json', dict(
        dataset=name, tau_s_px=TAU, radius_px=RADIUS, weights=[LAMBDA_G, LAMBDA_A], descriptor=config,
        multiples=[multiple], exif_width_m=exif_width_m, exif_px_per_native_px=exif_factor,
        rotation=('360 - FlightYawDegree per image' if yaw_mode == 'per_image'
                  else f'360 - median FlightYawDegree ({yaws[0]:.2f}) for every image'), method='single-scale copy of rung_sac.scale_search.search_one',
        reference=str(ds['reference']), reference_sha256=image_hash, database=str(ds['database']),
        database_vertices=len(reference['centers_px']), database_artifact_sha256=summary['artifact_sha256'],
        grid=summary['grid'], workers=WORKERS, cpu_count=os.cpu_count(), load_average_at_start=os.getloadavg()))
    write_json(run / 'prediction_manifest.json', dict(
        query_count=n, gps_position_read=False, inference_wall_seconds=perf_counter() - started,
        pool_wall_seconds=pool_seconds,
        artifacts={p.relative_to(inference).as_posix(): sha256(p) for p in sorted(inference.rglob('*')) if p.is_file()}))
    verify(run)
    return run


def verify(run):
    manifest = read_json(run / 'prediction_manifest.json')
    inference = run / 'inference'
    if manifest['artifacts'] != {p.relative_to(inference).as_posix(): sha256(p)
                                 for p in sorted(inference.rglob('*')) if p.is_file()}:
        raise ValueError(f'Frozen files of {run} disagree with the manifest')
    return manifest


def nearest_tile(xy, tile_xy, tile_ids):
    return tile_ids[int(np.argmin(np.linalg.norm(tile_xy - xy, axis=1)))]


def ranking(cands, tile_xy, tile_ids):
    out = []
    for xy in cands:
        t = nearest_tile(xy, tile_xy, tile_ids)
        if t not in out:
            out.append(t)
    return out


def evaluate(run, ds):
    manifest = verify(run)  # predictions are frozen before the GPS is read
    config = read_json(run / 'inference' / 'config.json')
    (reference, _, _), _ = load_reference(Path(config['database']), TAU, config['reference_sha256'], RADIUS)
    centers, ids = reference['centers_px'], reference['candidate_ids'].tolist()
    grid = ReferenceGrid(**config['grid'])
    spacing = np.asarray(grid.analysis_spacing_m)
    gsum = read_json(ds['gallery'] / 'summary.json')
    if gsum['test']['reference_sha256'] != config['reference_sha256']:
        raise ValueError('The DenseUAV gallery was cut from another image R')
    tiles = read_csv(ds['gallery'] / 'gallery.csv')
    tile_ids = [int(t['tile_id']) for t in tiles]
    tile_xy = np.array([[float(t['center_x_work_px']), float(t['center_y_work_px'])] for t in tiles])
    tile_pos = dict(zip(tile_ids, tile_xy))
    rows = {r['image']: r for r in read_csv(run / 'inference' / 'per_query.csv')}
    per_ref = {}
    for r in read_csv(run / 'inference' / 'per_reference.csv'):
        per_ref.setdefault(r['image'], []).append(r)

    gps = gps_positions(ds['queries'], set(rows))  # only now
    out = []
    for name in sorted(rows):
        row, truth = rows[name], to_work(grid, gps[name])
        err = lambda xy: float(np.linalg.norm((np.asarray(xy) - truth) * spacing))
        res = dict(image=name, gps_lon_deg=gps[name][0], gps_lat_deg=gps[name][1],
                   gps_x_work_px=truth[0], gps_y_work_px=truth[1], multiple=float(row['multiple']),
                   medoids=int(row['medoids']), failure=row['failure'])
        tiles_ok = [t for t in tile_ids if err(tile_pos[t]) <= CORRECT_RADIUS_M]
        res['correct_tiles_in_gallery'] = len(tiles_ok)
        if row.get('distance') not in (None, ''):
            v = centers[int(row['reference'])]
            c = v - [float(row['offset_x_px']), float(row['offset_y_px'])]
            refs = sorted(per_ref[name], key=lambda r: float(r['distance']))
            cand_v = [centers[int(r['reference'])] for r in refs]
            cand_c = [centers[int(r['reference'])] - [float(r['offset_x_px']), float(r['offset_y_px'])] for r in refs]
            rank_c, rank_v = ranking(cand_c, tile_xy, tile_ids), ranking(cand_v, tile_xy, tile_ids)
            first = lambda rk: next((i + 1 for i, t in enumerate(rk) if t in tiles_ok), '')
            top1 = rank_c[0]
            res.update(
                D_W=float(row['distance']), reference_index=int(row['reference']), reference_id=ids[int(row['reference'])],
                ref_x_work_px=v[0], ref_y_work_px=v[1],
                centre_x_work_px=c[0], centre_y_work_px=c[1],
                centre_error_m=err(c), vertex_error_m=err(v),
                top1_tile_id=top1, top1_tile_x_work_px=tile_pos[top1][0], top1_tile_y_work_px=tile_pos[top1][1],
                top1_tile_error_m=err(tile_pos[top1]),
                correct_tile_rank=first(rank_c), correct_tile_rank_by_vertex=first(rank_v),
                ranked_tiles=len(rank_c))
        else:
            res.update(centre_error_m=float('inf'))
        out.append(res)
    # WGS 84 of the estimated centre and of the matched reference vertex
    for res in out:
        if 'reference_index' in res:
            row = rows[res['image']]
            v = centers[res['reference_index']]
            c = v - [float(row['offset_x_px']), float(row['offset_y_px'])]
            ll = np.asarray(grid.native_to_lon_lat(grid.analysis_to_native(np.asarray([c, v], dtype=float))))
            res.update(centre_lon_deg=ll[0][0], centre_lat_deg=ll[0][1], ref_lon_deg=ll[1][0], ref_lat_deg=ll[1][1])
    timing = {r['image']: r for r in rows.values()}
    for res in out:
        t = timing[res['image']]
        res.update({k: float(t[k]) for k in ('seconds_total', 'seconds_load', 'seconds_describe', 'seconds_match')})
    cols = ['image', 'multiple', 'gps_lon_deg', 'gps_lat_deg', 'centre_lon_deg', 'centre_lat_deg', 'centre_error_m',
            'correct_tile_rank', 'D_W', 'reference_id', 'ref_lon_deg', 'ref_lat_deg', 'vertex_error_m',
            'top1_tile_id', 'top1_tile_error_m', 'correct_tile_rank_by_vertex', 'ranked_tiles', 'correct_tiles_in_gallery',
            'medoids', 'failure', 'gps_x_work_px', 'gps_y_work_px', 'centre_x_work_px', 'centre_y_work_px',
            'ref_x_work_px', 'ref_y_work_px', 'top1_tile_x_work_px', 'top1_tile_y_work_px', 'reference_index',
            'seconds_total', 'seconds_load', 'seconds_describe', 'seconds_match']
    output = create_run(run / 'evaluation')
    write_csv(output / 'per_query.csv', out, cols)
    e = np.array([r['centre_error_m'] for r in out])
    secs = np.array([r['seconds_total'] for r in out])
    summary = dict(queries=len(out), within_10=int((e <= 10).sum()), within_20=int((e <= 20).sum()),
                   within_50=int((e <= 50).sum()), median_m=float(np.median(e)), max_m=float(e.max()),
                   r_at_1=int(sum(r.get('correct_tile_rank') == 1 for r in out)),
                   seconds_per_query_mean=float(secs.mean()), seconds_per_query_median=float(np.median(secs)),
                   pool_wall_seconds=manifest['pool_wall_seconds'], workers=config['workers'],
                   load_average_at_start=config['load_average_at_start'])
    write_json(output / 'summary.json', summary)
    return output, summary


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--dataset', choices=sorted(DATASETS), action='append')
    parser.add_argument('--multiple', type=float, default=1.0)
    parser.add_argument('--yaw', choices=('per_image', 'median'), default='per_image')
    parser.add_argument('--run', type=lambda p: Path(p).resolve(), help='score an existing frozen run (one dataset)')
    args = parser.parse_args()
    root = HERE / 'runs' / f'multiple_{args.multiple:.3f}' / ('' if args.yaw == 'per_image' else 'median_yaw')
    for name in args.dataset or sorted(DATASETS):
        run = args.run or infer(name, DATASETS[name], args.multiple, root, args.yaw)
        print(f'{name}: frozen {run}', flush=True)
        output, summary = evaluate(run, DATASETS[name])
        print(f'{name}: evaluation {output}\n{json.dumps(summary, indent=1)}', flush=True)


if __name__ == '__main__':
    main()
