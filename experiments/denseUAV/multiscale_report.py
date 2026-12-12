"""Per-query table and paired statistics for a multi-scale DenseUAV evaluation (`evaluate.py score`).

Reads one `runs/evaluation/run*` made on a multi-scale gallery (`export_multiscale_gallery.py`), the
frozen DenseUAV ranking it scored and the camera GPS, and writes to a fresh runs/report/multiscale/run*/:
- `<name>_per_query.csv`: image, top1_tile_id, top1_tile_lon_deg, top1_tile_lat_deg, top1_tile_error_m,
  correct_tile_rank, gps_lon_deg, gps_lat_deg, correct_tiles_in_gallery, gallery_tiles (the columns of the
  earlier per-query files), plus multiple and tile_side_px of the top-1 tile; recomputed from the ranking
  and checked equal to the evaluation's per_query.csv;
- `summary.json` and `report.md`: R@1 with a Wilson 95 % interval, <= 10 / 20 / 50 m, median, max, the
  chosen multiples, the McNemar mid-p of R@1 against Feature 4 (scale search, same gallery) and the
  DenseUAV inference time.
A tile is correct within 15 m of the GPS (`evaluate.CORRECT_RADIUS_M`).
"""

import argparse
from collections import Counter
from math import sqrt
from pathlib import Path

import numpy as np
from scipy.stats import binom

from core.common import read_json, write_json
from experiments.denseUAV.evaluate import CORRECT_RADIUS_M, RUNS_ROOT, verify_manifest
from experiments.rung_sac.build_database import create_run
from experiments.rung_sac.common import gps_positions, read_csv, write_csv
from experiments.rung_sac.reference_grid import read_reference
from experiments.rung_sac.vertex_localization import to_work

FEATURE4 = 'Feature 4 (scale search, estimated centre)'


def wilson(k, n, z=1.959963984540054):
    p = k / n
    centre = (p + z * z / (2 * n)) / (1 + z * z / n)
    half = z * sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / (1 + z * z / n)
    return max(0.0, centre - half), min(1.0, centre + half)


def mcnemar_mid_p(b, c):
    """Two-sided McNemar mid-p on the discordant pairs b (only A correct) and c (only B correct)."""
    n = b + c
    if n == 0:
        return 1.0
    k = min(b, c)
    return float(min(1.0, 2 * (binom.cdf(k, n, 0.5) - 0.5 * binom.pmf(k, n, 0.5))))


def per_query(evaluation, label):
    metrics = read_json(evaluation / 'metrics.json')
    dataset = Path(metrics['dataset'])
    summary = read_json(dataset / 'summary.json')
    cfg = summary['config']['test']
    run = Path(metrics['results'][label]['source'])
    verify_manifest(run)
    tiles = {int(t['tile_id']): t for t in read_csv(dataset / 'gallery.csv')}
    xy = {i: np.array([float(t['center_x_work_px']), float(t['center_y_work_px'])]) for i, t in tiles.items()}
    grid, _, _ = read_reference(Path(cfg['reference']))
    spacing = np.asarray(grid.analysis_spacing_m)
    ranked = {}
    for r in sorted(read_csv(run / 'inference' / 'rankings.csv'), key=lambda r: int(r['rank'])):
        ranked.setdefault(r['image'], []).append(int(r['tile_id']))
    scored = {r['image']: r for r in read_csv(evaluation / 'per_query.csv')}
    gps = gps_positions(Path(cfg['queries']), set(scored))
    rows = []
    for name in sorted(scored):
        truth = to_work(grid, gps[name])
        dist = {i: float(np.linalg.norm((xy[i] - truth) * spacing)) for i in tiles}
        order = ranked[name]
        first = next((k + 1 for k, i in enumerate(order) if dist[i] <= CORRECT_RADIUS_M), '')
        top = tiles[order[0]]
        s = scored[name]
        if (int(s[f'{label} | top1_tile']) != order[0] or abs(float(s[f'{label} | error_m']) - dist[order[0]]) > 1e-6
                or s[f'{label} | first_correct_rank'] != str(first)):
            raise ValueError(f'{name}: recomputed ranking disagrees with {evaluation / "per_query.csv"}')
        rows.append(dict(image=name, top1_tile_id=order[0], top1_tile_lon_deg=float(top['longitude_deg']),
                         top1_tile_lat_deg=float(top['latitude_deg']), top1_tile_error_m=dist[order[0]],
                         correct_tile_rank=first, gps_lon_deg=float(gps[name][0]), gps_lat_deg=float(gps[name][1]),
                         correct_tiles_in_gallery=sum(d <= CORRECT_RADIUS_M for d in dist.values()),
                         gallery_tiles=len(tiles), multiple=float(top['multiple']), tile_side_px=int(top['tile_side_px']),
                         feature4_correct_tile_rank=s[f'{FEATURE4} | first_correct_rank']))
    return rows, metrics, run


def summarise(rows, metrics, label, run):
    n = len(rows)
    dense = [r['correct_tile_rank'] == 1 for r in rows]
    f4 = [r['feature4_correct_tile_rank'] == '1' for r in rows]
    b = sum(d and not f for d, f in zip(dense, f4))
    c = sum(f and not d for d, f in zip(dense, f4))
    e = np.array([r['top1_tile_error_m'] for r in rows])
    res = metrics['results'][label]
    return dict(
        queries=n, gallery_tiles=rows[0]['gallery_tiles'],
        denseuav_r_at_1=sum(dense), denseuav_r_at_1_wilson95=wilson(sum(dense), n),
        feature4_r_at_1=sum(f4), feature4_r_at_1_wilson95=wilson(sum(f4), n),
        within_10_m=int((e <= 10).sum()), within_20_m=int((e <= 20).sum()), within_50_m=int((e <= 50).sum()),
        median_m=float(np.median(e)), max_m=float(e.max()),
        evaluate_r_at_1=res['R@1'], evaluate_r_at_5=res['R@5'], evaluate_r_at_10=res['R@10'],
        chosen_multiples=dict(sorted(Counter(f'{r["multiple"]:.3f}' for r in rows).items())),
        mcnemar=dict(only_denseuav_correct=b, only_feature4_correct=c, mid_p=mcnemar_mid_p(b, c)),
        feature4=dict(r_at_1=metrics['results'][FEATURE4]['R@1'], source=metrics['results'][FEATURE4]['source']),
        inference_time=(run / 'inference' / 'inference_time.txt').read_text(encoding='utf-8').strip(),
        denseuav_run=str(run))


def report(name, s):
    lo, hi = s['denseuav_r_at_1_wilson95']
    flo, fhi = s['feature4_r_at_1_wilson95']
    n = s['queries']
    m = s['mcnemar']
    return '\n'.join([
        f'## {name}', '',
        f'{n} queries, {s["gallery_tiles"]} tiles (15 multiples). Correct tile: centre within {CORRECT_RADIUS_M:g} m of the GPS.', '',
        '| Method | R@1 | R@1 (%) | Wilson 95 % (%) | <= 10 m | <= 20 m | <= 50 m | Median (m) | Max (m) |',
        '|---|---:|---:|---|---:|---:|---:|---:|---:|',
        f'| DenseUAV multi-scale (top-1 tile centre) | {s["denseuav_r_at_1"]}/{n} | {100 * s["denseuav_r_at_1"] / n:.1f} | '
        f'{100 * lo:.1f} - {100 * hi:.1f} | {s["within_10_m"]}/{n} | {s["within_20_m"]}/{n} | {s["within_50_m"]}/{n} | '
        f'{s["median_m"]:.2f} | {s["max_m"]:.2f} |',
        f'| Feature 4 scale search (same gallery) | {s["feature4_r_at_1"]}/{n} | {100 * s["feature4_r_at_1"] / n:.1f} | '
        f'{100 * flo:.1f} - {100 * fhi:.1f} | | | | | |', '',
        f'McNemar on R@1: only DenseUAV correct {m["only_denseuav_correct"]}, only Feature 4 correct '
        f'{m["only_feature4_correct"]}, two-sided mid-p = {m["mid_p"]:.3g}.', '',
        'Chosen multiple of the top-1 tile: ' + ', '.join(f'{k} ({v})' for k, v in s['chosen_multiples'].items()) + '.', '',
        f'DenseUAV inference (test.py, GPU): {s["inference_time"]}.', ''])


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--evaluation', nargs=3, action='append', required=True, metavar=('NAME', 'EVALUATION', 'LABEL'),
                        help='a short name, an evaluate.py score run, and the DenseUAV label in it; repeatable')
    args = parser.parse_args()
    out = create_run(RUNS_ROOT / 'report' / 'multiscale')
    summaries, lines = {}, ['# DenseUAV with a 15-scale gallery vs Feature 4 scale search', '']
    for name, evaluation, label in args.evaluation:
        rows, metrics, run = per_query(Path(evaluation).resolve(), label)
        write_csv(out / f'{name}_per_query.csv', rows, list(rows[0]))
        summaries[name] = summarise(rows, metrics, label, run) | dict(evaluation=str(Path(evaluation).resolve()), label=label)
        lines.append(report(name, summaries[name]))
    write_json(out / 'summary.json', summaries)
    (out / 'report.md').write_text('\n'.join(lines), encoding='utf-8')
    print(f'Written: {out}')


if __name__ == '__main__':
    main()
