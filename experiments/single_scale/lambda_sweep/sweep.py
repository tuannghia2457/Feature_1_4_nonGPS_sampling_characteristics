"""Sweep r = lambda_a / lambda_g at ONE query scale, 1.00 x the EXIF footprint, on both Rung Sac sets.

No descriptor is computed. The squared block distances G and A saved by `rung_sac_lambda` are reused, and
only the arrays of multiple 1.000 are read. Before anything is written, r = 0.5 must reproduce the
independent run `single_scale/runs/multiple_1.000` image by image and the published counts; any
disagreement stops the script. The default weights stay lambda_g = 1, lambda_a = 0.5 whatever the sweep shows.

    python -B -m experiments.single_scale.lambda_sweep.sweep
"""

from pathlib import Path

import numpy as np

from core.common import write_json
from experiments.rung_sac.build_database import create_run, sha256
from experiments.rung_sac.common import gps_positions, load_reference, read_csv, write_csv
from experiments.rung_sac.reference_grid import ReferenceGrid
from experiments.rung_sac.vertex_localization import to_work
from experiments.rung_sac_lambda.lambda_sweep import RATIOS, rank_key, stats

HERE = Path(__file__).resolve().parent
EXPERIMENTS = HERE.parents[1]
DATA = Path('/workspace/Feature4/Dataset')
CURRENT = 0.5
SETS = {
    'rung_sac_1': dict(title='Rung Sac 1', demo='demo_1', queries=DATA / 'Rung_Sac_1/Rung_Sac_Demo_1',
                       reference=DATA / 'Rung_Sac_1/Rung_Sac_demo.png',
                       expected=dict(n=48, at10=19, at20=22, median=34.07, max=601.73)),
    'rung_sac_2': dict(title='Rung Sac 2', demo='demo_2', queries=DATA / 'Rung_Sac_2/Rung_Sac_Demo_2',
                       reference=DATA / 'Rung_Sac_2/Rung_Sac_demo_2.png',
                       expected=dict(n=14, at10=2, at20=10, median=14.03, max=173.38)),
}
METRICS = ('at5', 'at10', 'at20', 'at50', 'mean', 'median', 'p90', 'max')


def pick(g, a, r):
    """(score, query vertex, database vertex) with the smallest G + r A; r = inf uses A alone."""
    d = a if np.isinf(r) else g + r * a
    q, k = np.unravel_index(d.argmin(), d.shape)
    return float(d[q, k]), int(q), int(k)


def balance(matrices):
    """median G / median A over every query-database pair of the given matrices; no GPS."""
    return float(np.median(np.concatenate([g.ravel() for g, _, _ in matrices]))
                 / np.median(np.concatenate([a.ravel() for _, a, _ in matrices])))


def best_ratio(errors, ratios, names):
    """Most images within 20 m, then within 10 m, then the smallest median; the first ratio wins ties."""
    return min(ratios, key=lambda r: rank_key([errors[r][n] for n in names]))


def leave_one_out(errors, ratios, names):
    chosen = {n: best_ratio(errors, ratios, [m for m in names if m != n]) for n in names}
    return chosen, {n: errors[r][n] for n, r in chosen.items()}


def check_current(key, picks, errors, expected):
    """r = 0.5 against the independent single-scale run and the published numbers."""
    folder = EXPERIMENTS / 'single_scale/runs/multiple_1.000' / key / 'run/evaluation/run'
    known = {Path(r['image']).stem: r for r in read_csv(folder / 'per_query.csv')}
    if set(known) != set(errors) or any(float(r['multiple']) != 1 for r in known.values()):
        raise SystemExit(f'STOP {key}: the reference run covers other images or another scale')
    gap = max(abs(errors[n] - float(known[n]['centre_error_m'])) for n in errors)
    other = [n for n in errors if picks[n][2] != int(known[n]['reference_index'])]
    s = stats(list(errors.values()))
    wrong = {k: (s[k], v) for k, v in expected.items() if (round(s[k], 2) if isinstance(v, float) else s[k]) != v}
    if gap > 1e-6 or other or wrong:
        raise SystemExit(f'STOP {key}: r = 0.5 disagrees. Largest gap {gap} m, other vertices {other}, counts {wrong}')
    return gap


def evaluate(key):
    cfg = SETS[key]
    files = sorted((EXPERIMENTS / 'rung_sac_lambda/runs' / cfg['demo'] / 'matrices').glob('*.npz'))
    matrices = {}
    for path in files:
        with np.load(path) as data:
            matrices[path.stem] = tuple(data[f'{part}_1.000'] for part in ('G', 'A', 'xy'))
    names = list(matrices)
    database = EXPERIMENTS / key / 'runs/database/run/tau_s_20px_R_80px'
    (reference, _, _), summary = load_reference(database, 20, sha256(cfg['reference']), 80)
    centers = reference['centers_px']
    if any(g.shape != a.shape or g.shape != (len(xy), len(centers)) for g, a, xy in matrices.values()):
        raise SystemExit(f'STOP {key}: the saved matrices do not fit the database')
    r_bal = balance(matrices.values())
    ratios = sorted(set(RATIOS) | {r_bal})
    picks = {r: {n: pick(g, a, r) for n, (g, a, _) in matrices.items()} for r in ratios}

    grid = ReferenceGrid(**summary['grid'])  # GPS is read only from here on
    gps = {Path(n).stem: to_work(grid, p)
           for n, p in gps_positions(cfg['queries'], {f'{n}.JPG' for n in names}).items()}
    spacing = np.asarray(grid.analysis_spacing_m)
    errors = {r: {n: float(np.linalg.norm((centers[k] - matrices[n][2][q] - gps[n]) * spacing))
                  for n, (_, q, k) in picks[r].items()} for r in ratios}
    gap = check_current(key, picks[CURRENT], errors[CURRENT], cfg['expected'])
    best = best_ratio(errors, ratios, names)
    chosen, loo = leave_one_out(errors, ratios, names)
    return dict(names=names, ratios=ratios, r_bal=r_bal, best=best, picks=picks, errors=errors, chosen=chosen,
                loo=loo, gap=gap, vertices=len(centers), inputs={p.name: sha256(p) for p in files},
                same_as_best=[r for r in ratios if rank_key(list(errors[r].values()))
                              == rank_key(list(errors[best].values()))])


def rows_to_report(res):
    """(label, r, errors) in table order; r is None for leave-one-out."""
    out = [('geometry only', 0.0), ('current', CURRENT), ('equal weights', 1.0), ('swapped weights', 2.0),
           ('balance, no GPS', res['r_bal']), ('best in sample', res['best']), ('appearance only', float('inf'))]
    return [(label, r, res['errors'][r]) for label, r in out] + [('leave-one-out', None, res['loo'])]


def number(r, inf='inf'):
    return '' if r is None else inf if np.isinf(r) else f'{r:.4g}'


def write_tex(path, results):
    lines = ['% Generated by experiments/single_scale/lambda_sweep/sweep.py; query scale 1.00 x EXIF footprint only.',
             r'\begin{table}[t]', r'\centering',
             r'\caption{Effect of the weight ratio $r=\lambda_a/\lambda_g$ at a single query scale ($1.00\times$ the EXIF '
             r'footprint). Errors are distances from the estimated image centre to the camera GPS. The best-in-sample row '
             r'selects $r$ with the GPS of the same images and is optimistic. The default is $\lambda_g=1$, $\lambda_a=0.5$.}',
             r'\label{tab:weights-single-scale}', r'\begin{tabular}{lrrrrrr}', r'\toprule',
             r'Setting & $r$ & $\le 10$\,m & $\le 20$\,m & Median (m) & P90 (m) & Max (m) \\']
    for key, res in results.items():
        n = len(res['names'])
        lines += [r'\midrule', rf'\multicolumn{{7}}{{l}}{{\textit{{{SETS[key]["title"]} ({n} queries)}}}} \\']
        for label, r, e in rows_to_report(res):
            s = stats(list(e.values()))
            cells = [label, '--' if r is None else f'${number(r, chr(92) + "infty")}$', f'{s["at10"]}/{n}', f'{s["at20"]}/{n}',
                     *(f'{s[k]:.2f}' for k in ('median', 'p90', 'max'))]
            if label == 'current':
                cells = [rf'\textbf{{{c}}}' for c in cells]
            lines.append(' & '.join(cells) + r' \\')
    path.write_text('\n'.join(lines + [r'\bottomrule', r'\end{tabular}', r'\end{table}', '']), encoding='utf-8')


def write_summary(path, results):
    lines = ['# Weight ratio at one query scale (1.00 x the EXIF footprint)', '',
             'Only the 1.00 matrices are used; no value here comes from the 0.80 scale or the 15-scale search. '
             'tau_s = 20 px, R = 80 px. Error: estimated image centre to camera GPS. **Default kept: lambda_g = 1, '
             'lambda_a = 0.5 (r = 0.5).**', '']
    for key, res in results.items():
        n = len(res['names'])
        lines += [f'## {SETS[key]["title"]} ({n} queries, {res["vertices"]} database vertices)', '',
                  '| Setting | r | <= 5 m | <= 10 m | <= 20 m | <= 50 m | Mean (m) | Median (m) | P90 (m) | Max (m) |',
                  '|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|']
        for label, r, e in rows_to_report(res):
            s = stats(list(e.values()))
            lines.append(f'| {label} | {number(r) or "-"} | ' + ' | '.join(
                str(s[k]) if k.startswith('at') else f'{s[k]:.2f}' for k in METRICS) + ' |')
        picked = {number(r): list(res['chosen'].values()).count(r) for r in sorted(set(res['chosen'].values()))}
        lines += ['', f'- r_bal = median G / median A = {res["r_bal"]:.4f}, from the 1.00 matrices only, no GPS.',
                  f'- Ratios tied for best in sample: {", ".join(number(r) for r in res["same_as_best"])}.',
                  '- Leave-one-out choices (r: images): ' + ', '.join(f'{r}: {c}' for r, c in picked.items()) + '.',
                  f'- Check at r = 0.5: matches `single_scale/runs/multiple_1.000/{key}` for every image '
                  f'(largest gap {res["gap"]:.1e} m).', '']
    lines += ['## Method and limits', '',
              '- Selection rule (best in sample and leave-one-out): most images <= 20 m, then <= 10 m, then smallest '
              'median, over the ratio grid of `rung_sac_lambda` plus r_bal. The smallest r wins exact ties.',
              '- Best in sample uses the GPS of the images it is scored on, so it is optimistic; leave-one-out is the '
              'fairer number.', '- Neighbouring images overlap, so the images are not independent.', '']
    path.write_text('\n'.join(lines), encoding='utf-8')


def main():
    results = {key: evaluate(key) for key in SETS}  # both checks pass before any file is written
    out = create_run(HERE / 'runs')
    sweep, per_query = [], []
    for key, res in results.items():
        notes = {}
        for label, r, _ in rows_to_report(res)[:-1]:
            notes.setdefault(r, []).append(label)
        for r in res['ratios']:
            sweep.append(dict(dataset=key, query_scale='1.00', ratio=r, lambda_g=0 if np.isinf(r) else 1,
                              lambda_a=1 if np.isinf(r) else r, note='; '.join(notes.get(r, [])),
                              **stats(list(res['errors'][r].values()))))
        sweep.append(dict(dataset=key, query_scale='1.00', ratio='', lambda_g='', lambda_a='', note='leave-one-out',
                          **stats(list(res['loo'].values()))))
        for n in res['names']:
            for r in res['ratios']:
                _, q, k = res['picks'][r][n]
                per_query.append(dict(dataset=key, image=n, query_scale='1.00', ratio=r, query_vertex=q,
                                      reference_index=k, error_m=res['errors'][r][n], note='; '.join(notes.get(r, []))))
            per_query.append(dict(dataset=key, image=n, query_scale='1.00', ratio=res['chosen'][n], query_vertex='',
                                  reference_index='', error_m=res['loo'][n], note='leave-one-out'))
    write_csv(out / 'sweep_single_scale.csv', sweep, list(sweep[0]))
    write_csv(out / 'per_query_single_scale.csv', per_query, list(per_query[0]))
    write_tex(out / 'weights_single_scale.tex', results)
    write_summary(out / 'summary.md', results)
    write_json(out / 'provenance.json', dict(query_scale=1.0, script_sha256=sha256(Path(__file__)),
                                             matrices_sha256={k: r['inputs'] for k, r in results.items()}))
    print((out / 'summary.md').read_text(encoding='utf-8'))
    print(out)


if __name__ == '__main__':
    main()
