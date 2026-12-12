"""Multi-scale DenseUAV test gallery: the tiles of an `export_dataset.py` test set at 15 tile sizes.

Same queries, same 10 m grid and same `min_valid_fraction` as the source dataset; only the tile side
changes, side = multiple x EXIF footprint width, for the 15 multiples 0.65, 0.675, ..., 1.00 of
`rung_sac.scale_search.MULTIPLES`. DenseUAV's top-1 tile then chooses the scale as well as the place,
as Feature 4's scale search does. No training set is written and no model is retrained.

The tiles at multiple 1.00 come first and keep the tile ids of the source gallery; the export stops
(no `summary.json` is written) unless they equal the source tiles one by one (centre, WGS 84, valid
fraction and pixels), and unless every query image equals the source query image. The other multiples
follow, multiple by multiple, with new ids. The camera GPS is not read.

Writes a fresh runs/dataset/multiscale/<source label>/run*/ with `<test name>/query_drone/`,
`<test name>/gallery_satellite/`, `queries.csv`, `gallery.csv` (source columns plus `multiple`,
`tile_side_px`) and `summary.json` in the format `run_features.sh` and `evaluate.py` read.
"""

import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from PIL import Image

from core.common import read_json, write_json
from experiments.denseUAV.export_dataset import (RUNS_ROOT, crop, grid_centres, lon_lat, north_up_query,
                                                 query_geometry, save)
from experiments.rung_sac.build_database import create_run, sha256
from experiments.rung_sac.common import read_csv, write_csv
from experiments.rung_sac.reference_grid import ANALYSIS_GSD_M, read_reference
from experiments.rung_sac.scale_search import MULTIPLES

TILE_COLUMNS = ('tile_id', 'center_x_work_px', 'center_y_work_px', 'longitude_deg', 'latitude_deg', 'valid_fraction')


def pixels(path):
    with Image.open(path) as image:
        return np.asarray(image.convert('RGB'))


def same_tile(new, old):
    return (int(new['tile_id']) == int(old['tile_id'])
            and all(np.isclose(float(new[k]), float(old[k]), rtol=0, atol=1e-9) for k in TILE_COLUMNS[1:]))


def export(source, out):
    summary = read_json(source / 'summary.json')
    cfg = summary['config']['test']
    test_name = cfg.get('name', 'test_demo2')  # as run_features.sh
    src_test, test = source / test_name, out / test_name
    metadata, yaws, width_m, factor = query_geometry(Path(cfg['queries']))
    if not np.isclose(width_m, summary['test']['exif_width_m']) or not np.isclose(factor, summary['test']['exif_px_per_native_px']):
        raise ValueError('The EXIF footprint differs from the source dataset')
    grid, rgb, valid = read_reference(Path(cfg['reference']))
    if sha256(Path(cfg['reference'])) != summary['test']['reference_sha256']:
        raise ValueError('Image R differs from the one the source gallery was cut from')

    # Queries: regenerated with the same geometry, checked against the source pixels.
    queries = []
    for k, row in enumerate(metadata):
        name = Path(row['SourceFile']).name
        rel = Path('query_drone') / f'{k:06d}' / f'{Path(name).stem}.jpg'
        save(north_up_query(row, yaws[name], factor), test / rel)
        if not np.array_equal(pixels(test / rel), pixels(src_test / rel)):
            raise ValueError(f'Query {name} differs from the source query image {src_test / rel}')
        queries.append(dict(query_id=k, image=name, flight_yaw_deg=yaws[name]))
    if [(q['query_id'], q['image']) for q in queries] != [(int(q['query_id']), q['image'])
                                                          for q in read_csv(source / 'queries.csv')]:
        raise ValueError('queries.csv differs from the source dataset')

    # Tiles: multiple 1.00 first (source ids), then the other multiples.
    centres = grid_centres(grid.analysis_size_wh, cfg['stride_m'] / ANALYSIS_GSD_M)
    order = [1.0] + [float(m) for m in MULTIPLES if not np.isclose(m, 1.0)]
    tiles, jobs, sides = [], [], {}
    for multiple in order:
        side = int(round(multiple * width_m / ANALYSIS_GSD_M))
        sides[f'{multiple:.3f}'] = side
        for xy in centres:
            tile, fraction = crop(rgb, valid, xy, side)
            if fraction < cfg['min_valid_fraction']:
                continue
            tile_id = len(tiles)
            jobs.append((tile, test / 'gallery_satellite' / f'{tile_id:06d}' / f'tile_{tile_id:06d}.png'))
            lon, lat = lon_lat(grid, xy)
            tiles.append(dict(tile_id=tile_id, center_x_work_px=float(xy[0]), center_y_work_px=float(xy[1]),
                              longitude_deg=float(lon), latitude_deg=float(lat), valid_fraction=fraction,
                              multiple=multiple, tile_side_px=side))
    with ThreadPoolExecutor(max_workers=8) as pool:
        list(pool.map(lambda job: save(*job), jobs))

    # Check: the multiple 1.00 tiles equal the source gallery one by one.
    source_tiles = read_csv(source / 'gallery.csv')
    unit = [t for t in tiles if t['multiple'] == 1.0]
    if sides['1.000'] != summary['test']['tile_side_px'] or len(unit) != len(source_tiles):
        raise ValueError(f'Multiple 1.00 gives {len(unit)} tiles of {sides["1.000"]} px; the source has '
                         f'{len(source_tiles)} tiles of {summary["test"]["tile_side_px"]} px')
    for new, old in zip(unit, source_tiles):
        rel = Path('gallery_satellite') / f'{int(old["tile_id"]):06d}' / f'tile_{int(old["tile_id"]):06d}.png'
        if not same_tile(new, old) or not np.array_equal(pixels(test / rel), pixels(src_test / rel)):
            raise ValueError(f'Tile {old["tile_id"]} at multiple 1.00 differs from the source gallery')

    counts = {f'{m:.3f}': sum(t['multiple'] == m for t in tiles) for m in order}
    test_summary = dict(summary['test'], tiles=len(tiles), queries=len(queries),
                        multiples=order, tile_side_px_by_multiple=sides, tiles_by_multiple=counts,
                        tile_side_px=sides['1.000'])
    write_csv(out / 'queries.csv', queries, list(queries[0]))
    write_csv(out / 'gallery.csv', tiles, list(tiles[0]))
    write_json(out / 'summary.json', dict(
        config=summary['config'], train=None, test=test_summary,
        source_dataset=str(source), source_summary_sha256=sha256(source / 'summary.json'),
        check='multiple 1.00 tiles and all queries equal the source dataset (ids, centres, WGS 84, valid fraction, pixels)'))
    return counts


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--source', required=True, type=lambda p: Path(p).resolve(),
                        help='an export_dataset.py run, e.g. runs/dataset/run_2')
    args = parser.parse_args()
    label = read_json(args.source / 'summary.json')['config'].get('label', 'demo1_to_demo2')
    out = create_run(RUNS_ROOT / 'multiscale' / label)
    counts = export(args.source, out)
    print(f'Tiles per multiple: {counts}')
    print(f'Written: {out}')


if __name__ == '__main__':
    main()
