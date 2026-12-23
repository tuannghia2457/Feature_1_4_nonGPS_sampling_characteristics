"""Match every descriptor variant, freeze the predictions, then read GPS and score them.

    python -B -m experiments.prob_descriptor.evaluate --describe <demo_1 run> <demo_2 run>

Order of operations: (1) predictions of all settings on both datasets are written and hashed, without GPS;
(2) demo 1 is scored and one setting per variant is chosen by the rule in `selection_key`, fixed before any
result was seen, and saved to selected.json; (3) demo 2 is scored with those settings.

Variants: `baseline` (Phi, hard bins, D_W), `phi_soft` (Phi, soft bins, D_W), `p_hard` (p, hard bins, D_W),
`p_soft` (p, soft bins, D_W), `p_gauss` (p, optional soft bins, variance-weighted Gaussian score).
"""

import argparse
from itertools import product
from pathlib import Path

import numpy as np

from core.common import read_json, write_json
from experiments.prob_descriptor.integrals import bin_areas
from experiments.prob_descriptor.matching import gaussian_score, posterior_mass, squared_distance, variance_floor
from experiments.rung_sac.build_database import create_run, sha256
from experiments.rung_sac.common import gps_positions, read_csv, write_csv
from experiments.rung_sac.reference_grid import ReferenceGrid
from experiments.rung_sac.vertex_localization import to_work
from experiments.rung_sac_lambda.lambda_sweep import SETS, stats

HERE = Path(__file__).resolve().parent
VARIANTS = ('baseline', 'phi_soft', 'p_hard', 'p_soft', 'p_gauss')
CORRECT_M = 20.0
NEAR_PX = 50.0  # 10 m: hypotheses this close to the chosen centre support it


def settings(grid):
    s, l, f = grid['center_sigma_px'], grid['correlation_length_px'], grid['floor_fraction']
    out = [dict(variant='baseline', s=0), dict(variant='p_hard', s=0)]
    out += [dict(variant=v, s=x) for v in ('phi_soft', 'p_soft') for x in s if x]
    out += [dict(variant='p_gauss', s=x, l=y, floor=z) for x, y, z in product(s, l, f)]
    for o in out:
        o['id'] = '_'.join([o['variant']] + [f'{k}{o[k]:g}' for k in ('s', 'l', 'floor') if k in o])
    return out


def score_matrix(o, q, r, grid, gray):
    weights = (grid['lambda_g'], grid['lambda_a'])
    si = grid['center_sigma_px'].index(o['s'])
    if o['variant'] != 'p_gauss':
        key = 'phi_mean' if o['variant'] in ('baseline', 'phi_soft') else 'mean'
        return squared_distance(q[key][:, si], r[key][:, si], weights)
    li = grid['correlation_length_px'].index(o['l'])
    areas = bin_areas(np.linspace(0, grid['radius_px'], 5))
    var = [d['occupancy'][:, li] + d['jitter'][:, si] for d in (q, r)]
    return gaussian_score(q['mean'][:, si], r['mean'][:, si], *var, variance_floor(areas, o['floor'], gray), weights)


def predict(run, out, key):
    """Best pair per image, multiple and setting, with the implied image centre in working pixels."""
    summary = read_json(run / 'summary.json')
    grid, options = summary['grid'], settings(summary['grid'])
    with np.load(run / 'reference.npz') as data:
        reference = dict(data)
    rows = []
    for item in summary['images']:
        if item['failure']:
            continue
        with np.load(run / 'queries' / f'{item["image"]}_{item["multiple"]:.3f}.npz') as data:
            query = dict(data)
        centers = reference['centers_px'][None, :, :] - query['xy'][:, None, :]
        for o in options:
            score = score_matrix(o, query, reference, grid, summary['reference_gray'])
            i, j = np.unravel_index(score.argmin(), score.shape)
            other = np.linalg.norm(centers - centers[i, j], axis=-1) > NEAR_PX
            rows.append(dict(image=item['image'], multiple=item['multiple'], setting=o['id'], score=float(score[i, j]),
                             margin=float(score[other].min() - score[i, j]), reference=int(j),
                             x_px=float(centers[i, j, 0]), y_px=float(centers[i, j, 1]),
                             mass=posterior_mass(score.ravel(), centers.reshape(-1, 2),
                                                 np.ravel_multi_index((i, j), score.shape), NEAR_PX)
                             if o['variant'] == 'p_gauss' else ''))
    write_csv(out / f'predictions_{key}.csv', rows, list(rows[0]))


def load_errors(out, key, reference_grid):
    """errors[setting][multiple][image] in metres, and the same rows with an `error_m` field."""
    cfg, grid = SETS[key], ReferenceGrid(**reference_grid)
    names = {p.name for p in cfg['queries'].glob('*.JPG')}
    truth = {Path(n).stem: to_work(grid, g) for n, g in gps_positions(cfg['queries'], names).items()}
    rows = read_csv(out / f'predictions_{key}.csv')
    for row in rows:
        delta = np.array([float(row['x_px']), float(row['y_px'])]) - truth[row['image']]
        row['error_m'] = float(np.linalg.norm(delta * grid.analysis_spacing_m))
        row['multiple'], row['score'], row['margin'] = (float(row[k]) for k in ('multiple', 'score', 'margin'))
    return rows, sorted(truth)


def summarize(rows, names, fixed):
    """Scale search, one fixed multiple, and every multiple used alone; a missing match counts as a failure."""
    table = {}
    for row in rows:
        table.setdefault(row['setting'], {}).setdefault(row['image'], []).append(row)
    out = {}
    for name, images in table.items():
        search = {n: min(images[n], key=lambda r: r['score'])['error_m'] if n in images else np.inf for n in names}
        alone = {n: {r['multiple']: r['error_m'] for r in images.get(n, [])} for n in names}
        multiples = sorted({m for a in alone.values() for m in a})
        single = np.array([[alone[n].get(m, np.inf) for m in multiples] for n in names])
        out[name] = dict(search=search, fixed={n: alone[n].get(fixed, np.inf) for n in names}, single=single,
                         multiples=multiples, robust=float((single <= CORRECT_M).mean()))
    return out


def selection_key(result):
    """Declared before scoring: images within 20 m (search, then fixed), then within 10 m, then medians."""
    s, f = stats(list(result['search'].values())), stats(list(result['fixed'].values()))
    return -s['at20'], -f['at20'], -(s['at10'] + f['at10']), s['median'] + f['median']


def auc(score, correct):
    """Probability that a correct prediction has the larger confidence; ties count half."""
    a, b = np.asarray(score)[correct], np.asarray(score)[~correct]
    if not len(a) or not len(b):
        return None
    return float(((a[:, None] > b[None]).mean() + .5 * (a[:, None] == b[None]).mean()))


def confidence(rows, setting):
    """Confidence over all single-multiple predictions, which include enough failures to test it."""
    rows = [r for r in rows if r['setting'] == setting]
    correct = np.array([r['error_m'] <= CORRECT_M for r in rows])
    result = dict(predictions=len(rows), accuracy=float(correct.mean()),
                  auc_margin=auc([r['margin'] for r in rows], correct))
    if rows[0]['mass'] != '':
        mass = np.array([float(r['mass']) for r in rows])
        edges = [0, .5, .9, .99, 1.0000001]
        bins = [dict(low=a, high=min(b, 1), n=int(m.sum()), mean_mass=float(mass[m].mean()),
                     accuracy=float(correct[m].mean()))
                for a, b in zip(edges[:-1], edges[1:]) if (m := (mass >= a) & (mass < b)).any()]
        result.update(mean_mass=float(mass.mean()), auc_mass=auc(mass, correct), reliability=bins,
                      calibration_error=float(sum(b['n'] * abs(b['mean_mass'] - b['accuracy']) for b in bins) / len(rows)))
    return result


def compare(base, new):
    """Images gained and lost at 20 m, and a bootstrap interval over images of the change over single multiples."""
    names = list(base['search'])
    out = {}
    for mode in ('search', 'fixed'):
        b, n = (np.array([r[mode][x] for x in names]) <= CORRECT_M for r in (base, new))
        out[mode] = dict(gained=int((~b & n).sum()), lost=int((b & ~n).sum()))
    diff = (new['single'] <= CORRECT_M).mean(1) - (base['single'] <= CORRECT_M).mean(1)
    draws = np.random.default_rng(0).choice(diff, (10000, len(diff))).mean(1)
    return out | dict(single_change=float(diff.mean()),
                      single_change_ci95=[float(v) for v in np.percentile(draws, [2.5, 97.5])])


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--describe', type=Path, nargs=2, required=True, metavar=('DEMO_1', 'DEMO_2'))
    args = parser.parse_args()
    out = create_run(HERE / 'runs/evaluate')
    runs = dict(zip('12', (p.resolve() for p in args.describe)))
    for key, run in runs.items():
        predict(run, out, key)
    write_json(out / 'frozen.json', {f'predictions_{k}.csv': sha256(out / f'predictions_{k}.csv') for k in runs}
               | {'describe': {k: str(r) for k, r in runs.items()},
                  'summary_sha256': {k: sha256(r / 'summary.json') for k, r in runs.items()}})
    print('Predictions frozen; reading GPS', flush=True)

    selected, metrics = None, {}
    for key, run in runs.items():
        summary = read_json(run / 'summary.json')
        fixed = summary['grid']['fixed_multiple']
        rows, names = load_errors(out, key, summary['reference_grid'])
        results = summarize(rows, names, fixed)
        write_csv(out / f'all_settings_{key}.csv', [
            dict(setting=k, robust_at20=r['robust'], **{f'{m}_{a}': v for m in ('search', 'fixed')
                                                         for a, v in stats(list(r[m].values())).items()})
            for k, r in results.items()],
            ['setting', 'robust_at20'] + [f'{m}_{a}' for m in ('search', 'fixed') for a in stats([1.0])])
        if selected is None:
            options = settings(summary['grid'])
            selected = {v: min((o['id'] for o in options if o['variant'] == v),
                               key=lambda i: selection_key(results[i])) for v in VARIANTS}
            write_json(out / 'selected.json', selected)
        metrics[key] = {v: dict(setting=i, **{m: stats(list(results[i][m].values())) for m in ('search', 'fixed')},
                                multiples=results[i]['multiples'],
                                per_multiple_at20=(results[i]['single'] <= CORRECT_M).sum(0).tolist(),
                                robust_at20=results[i]['robust'], versus_baseline=compare(results['baseline_s0'], results[i]),
                                confidence=confidence(rows, i)) for v, i in selected.items()}
        write_csv(out / f'per_image_{key}.csv', [
            dict(image=n, **{f'{v}_{m}_m': results[i][m][n] for v, i in selected.items() for m in ('search', 'fixed')})
            for n in names], ['image'] + [f'{v}_{m}_m' for v in selected for m in ('search', 'fixed')])
    write_json(out / 'metrics.json', metrics)
    for key in metrics:
        for v, m in metrics[key].items():
            s, f, c = m['search'], m['fixed'], m['confidence']
            print(key, f'{m["setting"]:28s}', 'search', s['at5'], s['at10'], s['at20'], f'{s["median"]:.2f} {s["p90"]:.2f} {s["max"]:.1f}',
                  '| fixed', f['at5'], f['at10'], f['at20'], f'{f["median"]:.2f} {f["p90"]:.2f} {f["max"]:.1f}',
                  f'| robust {m["robust_at20"]:.3f}', m['versus_baseline'], 'auc', c['auc_margin'], c.get('auc_mass'),
                  'ECE', c.get('calibration_error'))
    print(out)


if __name__ == '__main__':
    main()
