"""Share of queries within 20 m of the camera GPS at each single scale multiple: `figure.py <evaluate run>`."""

from pathlib import Path
import sys

import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt

from core.common import read_json

SERIES = (('baseline', 'baseline: Phi, hard bins', '#257de0', 'o'),
          ('phi_soft', 'Phi, soft bins', '#f47230', 's'),
          ('p_soft', 'crown probability p, soft bins', '#00b894', '^'),
          ('p_gauss', 'p, soft bins, variance-weighted score', '#f2a600', 'D'))


def draw(run):
    metrics = read_json(run / 'metrics.json')
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.6), sharey=True, layout='constrained')
    for ax, (key, data) in zip(axes, metrics.items()):
        n = data['baseline']['search']['n']
        for name, label, colour, marker in SERIES:
            ax.plot(data[name]['multiples'], [100 * v / n for v in data[name]['per_multiple_at20']], color=colour,
                    marker=marker, ms=6, lw=2, mec='white', mew=.8, label=label)
        ax.set_title(f'Rung Sac demo {key} ({n} queries)', color='#191919')
        ax.set_xlabel('query scale (multiple of the EXIF footprint)', color='#666666')
        ax.set_ylim(0, 103)
        ax.grid(axis='y', color='#e6e6e6', lw=.8)
        ax.spines[['top', 'right']].set_visible(False)
        ax.tick_params(colors='#666666')
    axes[0].set_ylabel('queries within 20 m of GPS (%)', color='#666666')
    fig.legend(*axes[0].get_legend_handles_labels(), loc='outside lower center', ncols=2, frameon=False)
    path = run / 'figures' / 'success_by_scale.png'
    path.parent.mkdir(exist_ok=True)
    fig.savefig(path, dpi=140)
    print(path)


if __name__ == '__main__':
    draw(Path(sys.argv[1]).resolve())
