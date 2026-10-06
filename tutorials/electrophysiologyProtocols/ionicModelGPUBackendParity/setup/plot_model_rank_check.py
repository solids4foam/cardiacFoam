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
    parser.add_argument('--model', help='runtime model name when a study contains multiple models')
    args = parser.parse_args()
    data = json.loads((args.study / 'pipeline/results.json').read_text())
    model = args.model or data['metadata']['models'][0]
    records = [r for r in data['records'] if r['model'] == model]
    title = model.replace('compactBatched', '').replace('Batched', '')
    steps = data['metadata']['steps'] // 2
    fig, axes = plt.subplots(1, 2, figsize=(13, 5))
    variants = [('host', 'CPU', '#148a65'), ('cuda', 'GPU fused', '#2077b4'),
                ('cuda-separate', 'GPU separate', '#d98226')]
    for variant, label, color in variants:
        if not any(r['variant'] == variant for r in records):
            continue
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
        ax.set_ylabel(f'Seconds per final {steps} updates')
        ax.grid(alpha=.2)
        ax.legend(fontsize=8)
    axes[0].set_title('Solver elapsed: median and retained min/max')
    axes[1].set_title('Typical ionic time and diffusion phase plateau')
    fig.suptitle(f'{title}, 52,500 cells: three retained untraced repetitions')
    fig.text(.5, .02, 'Phase maxima can belong to different ranks. CPU topology recorded separately. '
             'One mesh/settings only.', ha='center', fontsize=9)
    fig.tight_layout(rect=(0, .06, 1, .93))
    for suffix in ('png', 'pdf'):
        fig.savefig(args.study / f'MODEL_RANK_SCALING.{suffix}', dpi=180)
    plt.close(fig)


if __name__ == '__main__':
    main()
