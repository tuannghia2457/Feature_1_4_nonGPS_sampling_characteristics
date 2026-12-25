"""Figure 3 and the per-image error table of the paper, at ONE query scale (1.00 x the EXIF footprint).

    python -B -m experiments.paper_outputs.make_paper_outputs

Reads saved results only: `single_scale/runs/multiple_1.000` (Ours) and the single-scale DenseUAV runs
fine-tuned on the other set. Errors and R@1 are recomputed from positions and compared with the stored
values and with the numbers given for the paper (EXPECTED). Any disagreement stops before a file is written.
"""

from math import comb
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.patches import Rectangle
import numpy as np
from PIL import Image

from core.common import read_json
from experiments.rung_sac.common import read_csv, write_csv

OUT = Path(__file__).resolve().parent
EXP = OUT.parent
RADIUS_M = 15.0
SETS = {
    'Rung Sac 1': dict(ours='rung_sac_1', dense='run_6', label='DenseUAV fine-tuned on demo 2', tiles=760),
    'Rung Sac 2': dict(ours='rung_sac_2', dense='run_4', label='DenseUAV fine-tuned on demo 1', tiles=194),
}
# n, <= 10 m, <= 20 m, <= 50 m, median, maximum, R@1
EXPECTED = {('Rung Sac 1', 'ours'): (48, 19, 22, 27, 34.07, 601.73, 20),
            ('Rung Sac 1', 'denseuav'): (48, 6, 11, 15, 164.74, 506.50, 9),
            ('Rung Sac 2', 'ours'): (14, 2, 10, 12, 14.03, 173.38, 7),
            ('Rung Sac 2', 'denseuav'): (14, 4, 8, 13, 16.23, 86.68, 6)}
EXPECTED_P = {'Rung Sac 1': '0.008', 'Rung Sac 2': '0.73'}
FIGURE_ROWS = {'DJI_0034': 86.7, 'DJI_0029': 33.4, 'DJI_0036': 32.5, 'DJI_0040': 28.3}


def require(condition, message):
    if not condition:
        raise SystemExit('STOP: ' + message)


def mid_p(b, c):
    """Two-sided McNemar mid-p for b and c discordant pairs."""
    n, k = b + c, min(b, c)
    pmf = [comb(n, i) / 2 ** n for i in range(k + 1)]
    return min(1.0, 2 * (sum(pmf) - pmf[k] / 2)) if n else 1.0


def rel(path):
    return Path(path).resolve().relative_to(EXP.parent).as_posix()


def load(name):
    cfg = SETS[name]
    run = EXP / 'single_scale/runs/multiple_1.000' / cfg['ours'] / 'run'
    config = read_json(run / 'inference/config.json')
    require(config['multiples'] == [1.0] and config['weights'] == [1.0, 0.5] and config['tau_s_px'] == 20
            and config['radius_px'] == 80, f'{name}: Ours was run with other settings')
    evaluation = EXP / 'denseUAV/runs/evaluation' / cfg['dense']
    metrics = read_json(evaluation / 'metrics.json')
    dataset, source = Path(metrics['dataset']), Path(metrics['results'][cfg['label']]['source'])
    gallery = read_csv(dataset / 'gallery.csv')
    require(len(gallery) == cfg['tiles'], f'{name}: gallery has {len(gallery)} tiles')
    tiles = {int(t['tile_id']): np.array([float(t['center_x_work_px']), float(t['center_y_work_px'])]) for t in gallery}
    spacing = np.array(read_json(dataset / 'summary.json')['test']['grid']['analysis_spacing_m'])
    ids, xy = np.array(sorted(tiles)), np.array([tiles[t] for t in sorted(tiles)])
    dense = {r['image']: r for r in read_csv(evaluation / 'per_query.csv')}
    rows = []
    for r in read_csv(run / 'evaluation/run/per_query.csv'):
        gps = np.array([float(r['gps_x_work_px']), float(r['gps_y_work_px'])])
        centre = np.array([float(r['centre_x_work_px']), float(r['centre_y_work_px'])])
        d = dense.pop(r['image'])
        metres = lambda p: float(np.linalg.norm((p - gps) * spacing))
        ours_tile = int(ids[np.argmin(np.linalg.norm(xy - centre, axis=1))])
        dense_tile = int(d[f'{cfg["label"]} | top1_tile'])
        row = dict(image=Path(r['image']).stem, ours_error=metres(centre), ours_tile=ours_tile,
                   ours_tile_error=metres(tiles[ours_tile]), denseuav_error=metres(tiles[dense_tile]), dense_tile=dense_tile,
                   nearest_tile=int(ids[np.argmin(np.linalg.norm((xy - gps) * spacing, axis=1))]))
        row['ours_r1'], row['denseuav_r1'] = row['ours_tile_error'] <= RADIUS_M, row['denseuav_error'] <= RADIUS_M
        require(float(r['multiple']) == 1 and ours_tile == int(r['top1_tile_id'])
                and abs(row['ours_error'] - float(r['centre_error_m'])) < 1e-6
                and row['ours_r1'] == (r['correct_tile_rank'] == '1'), f'{name} {row["image"]}: Ours differs from its run')
        require(abs(row['denseuav_error'] - float(d[f'{cfg["label"]} | error_m'])) < 1e-6
                and row['denseuav_r1'] == (d[f'{cfg["label"]} | first_correct_rank'] == '1'),
                f'{name} {row["image"]}: DenseUAV differs from its evaluation')
        rows.append(row)
    require(not dense, f'{name}: images only in DenseUAV: {list(dense)}')
    return dict(rows=sorted(rows, key=lambda r: r['image']), dataset=dataset,
                sources=dict(ours=rel(run / 'evaluation/run/per_query.csv'), denseuav=rel(evaluation / 'per_query.csv'),
                             ranking=rel(source / 'inference/rankings.csv'), gallery=rel(dataset / 'gallery.csv')))


def step_zero(data):
    table = []
    for (name, method), expected in EXPECTED.items():
        rows = data[name]['rows']
        e = np.array([r[f'{method}_error'] for r in rows])
        got = (len(e), *(int((e <= t).sum()) for t in (10, 20, 50)), round(float(np.median(e)), 2),
               round(float(e.max()), 2), sum(r[f'{method}_r1'] for r in rows))
        require(got == expected, f'{name} {method}: got {got}, expected {expected}')
        table.append((name, method, got))
    tests = {}
    for name, expected in EXPECTED_P.items():
        rows = data[name]['rows']
        b = sum(r['ours_r1'] and not r['denseuav_r1'] for r in rows)
        c = sum(r['denseuav_r1'] and not r['ours_r1'] for r in rows)
        p = mid_p(b, c)
        require(f'{p:.{len(expected) - 2}f}' == expected, f'{name}: mid-p {p}, expected {expected}')
        tests[name] = (b, c, p)
    rows = {r['image']: r for r in data['Rung Sac 2']['rows']}
    worst = sorted(rows.values(), key=lambda r: -r['denseuav_error'])[:4]
    require({r['image']: round(r['denseuav_error'], 1) for r in worst} == FIGURE_ROWS
            and [r['image'] for r in worst] == list(FIGURE_ROWS), 'the four figure rows differ')
    a, b = rows['DJI_0034'], rows['DJI_0040']
    require((round(a['ours_error'], 1), round(a['ours_tile_error'], 1), a['ours_r1']) == (16.8, 21.7, False), 'DJI_0034')
    require((round(b['ours_error'], 1), b['ours_r1']) == (173.4, False), 'DJI_0040')
    require(rows['DJI_0029']['ours_r1'] and rows['DJI_0036']['ours_r1'], 'DJI_0029 or DJI_0036')
    return table, tests


def square(image):
    """White padding to a square; nothing is cropped."""
    side = max(image.size)
    out = Image.new('RGB', (side, side), 'white')
    out.paste(image, ((side - image.width) // 2, (side - image.height) // 2))
    return out


def figure(data):
    """Drawn at its printed width of 14 cm, so the font sizes below are the printed sizes."""
    dataset = data['dataset']
    rows = {r['image']: r for r in data['rows']}
    ids = {Path(r['image']).stem: int(r['query_id']) for r in read_csv(dataset / 'queries.csv')}
    test = dataset / 'test_demo2'
    tile = lambda i: Image.open(test / 'gallery_satellite' / f'{i:06d}' / f'tile_{i:06d}.png').convert('RGB')
    plt.rcParams.update({'font.family': 'DejaVu Sans', 'pdf.fonttype': 42})
    width, gap, text, head, margin = 14 / 2.54, .07, .19, .2, .04
    side = (width - 2 * margin - 3 * gap) / 4
    height = head + 4 * (text + side) + 3 * gap + 2 * margin
    fig = plt.figure(figsize=(width, height), facecolor='white')
    for j, title in enumerate(('Query (north-up)', 'DenseUAV, top-1 tile', 'Ours, nearest tile', 'Tile nearest to GNSS')):
        fig.text((margin + j * (side + gap) + side / 2) / width, 1 - (margin + head / 2) / height, title, fontsize=8,
                 weight='bold', ha='center', va='center')
    for i, name in enumerate(FIGURE_ROWS):
        r = rows[name]
        query = Image.open(test / 'query_drone' / f'{ids[name]:06d}' / f'{name}.jpg').convert('RGB')
        panels = ((square(query), name, None), (tile(r['dense_tile']), f'error {r["denseuav_error"]:.1f} m', r['denseuav_r1']),
                  (tile(r['ours_tile']), f'error {r["ours_error"]:.1f} m', r['ours_r1']), (tile(r['nearest_tile']), 'reference', None))
        top = margin + head + i * (text + side + gap)
        for j, (image, label, correct) in enumerate(panels):
            left = margin + j * (side + gap)
            ax = fig.add_axes([left / width, 1 - (top + text + side) / height, side / width, side / height])
            ax.imshow(image)
            ax.set_axis_off()
            colour = {None: '#8c8c8c', True: '#00851a', False: '#d11f1f'}[correct]
            ax.add_patch(Rectangle((0, 0), 1, 1, transform=ax.transAxes, fill=False, ec=colour,
                                   lw=.6 if correct is None else 2.2, clip_on=False))
            if correct is not None:
                label += ', correct' if correct else ', wrong'
            fig.text((left + side / 2) / width, 1 - (top + text / 2) / height, label, fontsize=7.5, ha='center', va='center')
    for suffix in ('png', 'pdf'):
        fig.savefig(OUT / f'Figure_3.{suffix}', dpi=300, facecolor='white')
    plt.close(fig)


def tex_tables(path):
    """LaTeX generated from the CSV just written."""
    rows = read_csv(path)
    mark = lambda v: r'$\checkmark$' if v == '1' else '--'
    cells = lambda r: ' & '.join([r['image'].replace('_', r'\_'), r['ours_error_m'], mark(r['ours_r1']),
                                  r['denseuav_error_m'], mark(r['denseuav_r1'])])
    lines = ['% Generated by experiments/paper_outputs/make_paper_outputs.py from per_query_single_scale.csv. Do not edit.']
    for name, label, blocks in (('Rung Sac 1', 'tab:perquery_rs1', 2), ('Rung Sac 2', 'tab:perquery_rs2', 1)):
        part = [r for r in rows if r['dataset'] == name]
        size = len(part) // blocks
        caption = (f'Per-image localization errors on {name.replace(" 1", "~1").replace(" 2", "~2")} ({len(part)} queries) '
                   r'at the predicted footprint, that is, with every query resampled once to $1.00\times$ the ground footprint '
                   'computed from the EXIF altitude and field of view (median over the image set). The error of Ours is the distance from the estimated '
                   'image center to the camera GNSS position; the error of DenseUAV is the distance from the center of its '
                   'top-1 tile to that position. R@1 is correct ($\\checkmark$) when the center of the top-ranked tile lies '
                   'within 15\\,m of the camera GNSS position and wrong (--) otherwise; for Ours, the top-ranked tile is the '
                   'one nearest to the estimated image center.')
        group = r' & \multicolumn{2}{c}{Ours} & \multicolumn{2}{c}{DenseUAV}'
        rules = ''.join(rf'\cmidrule(lr){{{5 * b + 2}-{5 * b + 3}}}\cmidrule(lr){{{5 * b + 4}-{5 * b + 5}}}' for b in range(blocks))
        lines += ['', r'\begin{table}[H]', r'\centering', rf'\caption{{{caption}}}', rf'\label{{{label}}}',
                  r'\begin{adjustbox}{max width=\textwidth}',
                  r'\begin{tabular}{' + r'@{\hspace{2em}}'.join(['lrcrc'] * blocks) + '}', r'\toprule',
                  ' & '.join([group] * blocks) + r' \\', rules,
                  ' & '.join(['Image & Error (m) & R@1 & Error (m) & R@1'] * blocks) + r' \\', r'\midrule']
        lines += [' & '.join(cells(part[b * size + i]) for b in range(blocks)) + r' \\' for i in range(size)]
        lines += [r'\bottomrule', r'\end{tabular}', r'\end{adjustbox}', r'\end{table}']
    (OUT / 'per_query_table.tex').write_text('\n'.join(lines) + '\n', encoding='utf-8')


def summary(data, table, tests):
    lines = ['# Kết quả xuất cho bài báo, 1 tỉ lệ query (1,00 × EXIF)', '',
             'Tạo bằng `python -B -m experiments.paper_outputs.make_paper_outputs`. Chỉ đọc kết quả đã lưu, không chạy lại '
             'mô hình hay descriptor. Không có số nào từ mức 0,80 hoặc lượt dò 15 tỉ lệ.', '',
             '## Bước 0: khớp toàn bộ', '',
             '| Dataset | Method | Queries | <= 10 m | <= 20 m | <= 50 m | Median (m) | Max (m) | R@1 |',
             '|---|---|---:|---:|---:|---:|---:|---:|---:|']
    for name, method, (n, a, b, c, med, high, r1) in table:
        lines.append(f'| {name} | {"Ours" if method == "ours" else "DenseUAV"} | {n} | {a} | {b} | {c} | {med:.2f} | {high:.2f} | {r1}/{n} |')
    lines += ['', '| Dataset | Only Ours correct | Only DenseUAV correct | McNemar mid-p |', '|---|---:|---:|---:|']
    lines += [f'| {k} | {b} | {c} | {p:.4f} |' for k, (b, c, p) in tests.items()]
    lines += ['', 'Sai số và R@1 của cả 62 ảnh được tính lại từ tọa độ và trùng giá trị đã lưu (lệch dưới 1e-6 m).', '',
              '## Nguồn', '']
    for name, d in data.items():
        lines += [f'- **{name}**'] + [f'  - {k}: `{v}`' for k, v in (
            ('Ours', d['sources']['ours']), ('DenseUAV, sai số và tile top-1', d['sources']['denseuav']),
            ('DenseUAV, xếp hạng gốc', d['sources']['ranking']), ('Tọa độ tile', d['sources']['gallery']))]
    lines += [f'- **Ảnh trong Figure 3:** `{rel(data["Rung Sac 2"]["dataset"])}/test_demo2/`', '',
              '## Ghi chú', '',
              '- Figure 3: ảnh query giữ trọn khung sau khi xoay, đệm trắng thành hình vuông (653 px), còn tile là 523 px. '
              'Hai loại vì vậy hiển thị lệch tỉ lệ khoảng 25 %.',
              '- Cột "Ours": hình là tile gần tâm ảnh ước lượng nhất, số là sai số của tâm ảnh ước lượng. R@1 xét theo tâm tile, '
              'nên DJI_0034 ghi 16,8 m; tâm tile cách 21,7 m.',
              '- "Predicted footprint" trong caption được hiểu là vùng phủ mặt đất tính từ độ cao và góc nhìn trong EXIF, lấy trung vị trên cả tập (mức 1,00).',
              '- `$\\checkmark$` cần `amssymb`; `[H]` cần `float`.',
              '- `per_query_single_scale.csv` ở đây khác file cùng tên trong `single_scale/lambda_sweep/runs/run/` (file đó quét λ).', '',
              '## Phần thiếu', '',
              '- **`cangio_descriptors.csv` không được xuất.** Không tìm thấy descriptor 128 chiều của 7 điểm v1–v7 và 4 điểm B1–B4 '
              'trong repo hay `Dataset/`. Lịch sử Git chỉ có descriptor của ví dụ Can Gio khác (ảnh 876 × 1095, 21 điểm). '
              'Ảnh gốc 2048 × 1536 của ví dụ cũng không có, nên không tính lại được.', '']
    (OUT / 'summary.md').write_text('\n'.join(lines), encoding='utf-8')


def main():
    data = {name: load(name) for name in SETS}
    table, tests = step_zero(data)
    print('Step 0 passed', tests, flush=True)
    path = OUT / 'per_query_single_scale.csv'
    require(not path.exists(), f'{path} exists; move the earlier output first')
    write_csv(path, [dict(dataset=name, image=r['image'], ours_error_m=f'{r["ours_error"]:.2f}', ours_r1=int(r['ours_r1']),
                          denseuav_error_m=f'{r["denseuav_error"]:.2f}', denseuav_r1=int(r['denseuav_r1']))
                     for name, d in data.items() for r in d['rows']],
              ['dataset', 'image', 'ours_error_m', 'ours_r1', 'denseuav_error_m', 'denseuav_r1'])
    tex_tables(path)
    figure(data['Rung Sac 2'])
    summary(data, table, tests)


if __name__ == '__main__':
    main()
