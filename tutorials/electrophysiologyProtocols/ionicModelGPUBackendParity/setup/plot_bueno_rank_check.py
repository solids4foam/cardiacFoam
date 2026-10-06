#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Plot repeated solver timings separately from typical/critical phase timings."""
import argparse
import json
import statistics
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--study', type=Path, required=True)
    args = parser.parse_args()
    records = json.loads((args.study / 'pipeline/results.json').read_text())['records']
    fig, axes = plt.subplots(1, 2, figsize=(13, 5))
    variants = [('host', 'CPU', '#148a65'), ('cuda', 'GPU fused', '#2077b4'),
                ('cuda-separate', 'GPU separate', '#d98226')]
    for variant, label, color in variants:
        samples = [[r for r in records if r['retained'] and r['variant'] == variant and r['ranks'] == n]
                   for n in (24, 48)]
        values = [[r['second_half_seconds'] for r in rs] for rs in samples]
        medians = [statistics.median(v) for v in values]
        axes[0].errorbar([24, 48], medians,
                         yerr=[[m-min(v) for m, v in zip(medians, values)],
                               [max(v)-m for m, v in zip(medians, values)]],
                         marker='o', capsize=5, color=color, label=label)
        typical = [statistics.median(r['median_rank_ionic_seconds'] for r in rs) for rs in samples]
        diffusion = [statistics.median(r['max_rank_diffusion_seconds'] for r in rs) for rs in samples]
        axes[1].plot([24, 48], typical, 'o-', color=color, label=label+' typical ionic')
        axes[1].plot([24, 48], diffusion, 's--', color=color, label=label+' max diffusion')
    for ax in axes:
        ax.set_xticks([24, 48])
        ax.set_xlabel('MPI ranks; GPU variants share one physical GPU')
        ax.set_ylabel('Seconds per final 200 updates')
        ax.grid(alpha=.2)
        ax.legend(fontsize=8)
    axes[0].set_title('Solver elapsed: median and retained min/max')
    axes[1].set_title('Typical ionic time and diffusion phase plateau')
    fig.suptitle('Bueno–Orovio, 52,500 cells: three retained untraced repetitions')
    fig.text(.5, .02, 'Phase maxima can belong to different ranks. 24 workers are GPU-local; '
             '48 span both CPU sockets. One mesh/settings only.', ha='center', fontsize=9)
    fig.tight_layout(rect=(0, .06, 1, .93))
    for suffix in ('png', 'pdf'):
        fig.savefig(args.study / f'BUENO_RANK_SCALING.{suffix}', dpi=180)
    plt.close(fig)


if __name__ == '__main__':
    main()
