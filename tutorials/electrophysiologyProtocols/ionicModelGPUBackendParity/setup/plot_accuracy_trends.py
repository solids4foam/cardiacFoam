#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Plot completed accuracy/runtime data without mixing numerical controls."""
import argparse
import csv
import json
import math
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--study', type=Path, required=True)
    args = parser.parse_args()
    rows = list(csv.DictReader((args.study / 'FULL_ACCURACY_TABLE.csv').open()))
    originals = {}
    for stage in ('gpu', 'ionic-controls', 'high-outer', 'coarse-ionic', 'cpu-rkf', 'boundary-rkf'):
        for row in json.loads((args.study / stage / 'work-precision.json').read_text())['records']:
            originals[row['case']] = row
    families = [('cuda', 'godunov', 'euler'), ('cuda', 'godunov', 'rushLarsen'),
                ('cuda', 'sbdf2', 'euler'), ('cuda', 'sbdf2', 'rushLarsen'),
                ('host', 'godunov', 'RKF45'), ('host', 'sbdf2', 'RKF45')]
    colors = ['#0068a8', '#148a65', '#ba5c00', '#a93573', '#6453a4', '#775c3b']
    fig, axes = plt.subplots(2, 2, figsize=(14, 10))
    for family, color in zip(families, colors):
        backend, scheme, method = family
        label = f"{'GPU' if backend == 'cuda' else 'CPU'} {scheme} / {method}"
        measured = [r for r in rows if (r['backend'], r['coupling'], r['integrator']) == family
                    and r['outcome'] != 'NaN']
        controlled = [r for r in measured if method == 'RKF45'
                      or int(r['substeps']) == math.ceil(float(r['dt_seconds']) / 2e-6 - 1e-10)]
        controlled.sort(key=lambda r: float(r['dt_seconds']))
        x = [float(r['dt_seconds']) * 1e6 for r in controlled]
        axes[0, 0].plot(x, [float(r['wall_seconds']) for r in controlled], 'o-', color=color, label=label)
        axes[0, 1].plot(x, [float(r['AT_percent']) for r in controlled], 'o-', color=color, label=label)
        temporal = [r for r in controlled if r['case'] in originals]
        axes[1, 0].plot([float(r['dt_seconds']) * 1e6 for r in temporal],
                        [max(originals[r['case']]['propagation_errors']['activation_percent'][2:])
                         for r in temporal], 'o-', color=color, label=label)
        for accepted, marker in [(True, 'o'), (False, 'x')]:
            selected = [r for r in measured if (r['outcome'] == 'Pass') == accepted]
            axes[1, 1].scatter([float(r['wall_seconds']) for r in selected],
                              [max(float(r[k]) for k in ('AT_percent', 'CV_percent', 'segment_percent'))
                               for r in selected], color=color, marker=marker, alpha=.8,
                              label=label if accepted else None)
    titles = ['Runtime: fixed ionic step ≤2 µs or adaptive RKF45',
              'Activation error against finest reference',
              'Activation error against same-mesh reference',
              'All finite numerical settings: accuracy versus runtime']
    for ax, title in zip(axes.flat, titles):
        ax.set_title(title)
        ax.set_xscale('log')
        ax.set_yscale('log')
        ax.grid(True, which='both', alpha=.2)
    axes[0, 0].set_ylabel('Wall time for 55 ms (s)')
    axes[0, 1].set_ylabel('Maximum downstream activation error (%)')
    axes[1, 0].set_ylabel('Maximum downstream activation error (%)')
    axes[1, 1].set_ylabel('Largest required activation/CV error (%)')
    for ax in (axes[0, 0], axes[0, 1], axes[1, 0]):
        ax.set_xlabel('Outer timestep (µs)')
    axes[1, 1].set_xlabel('Wall time for 55 ms (s)')
    for ax in (axes[0, 1], axes[1, 0], axes[1, 1]):
        ax.axhline(2, color='black', linestyle='--', linewidth=1)
    axes[0, 0].legend(fontsize=8)
    axes[1, 1].annotate('GPU Godunov/RL\n25 µs, 4 substeps', xy=(41.7526, .323916),
                        xytext=(85, .38), arrowprops={'arrowstyle': '->'}, fontsize=9)
    fig.suptitle('TWorld, 52,500 cells, 24 MPI ranks, one GPU; frozen implementation', fontsize=14)
    fig.text(.5, .01,
             'Finest reference: 210,000 cells / 0.25 µs. Same-mesh reference: 52,500 cells / 0.5 µs.\n'
             'Lower-right circles = accepted, crosses = above 2%; 25 NaN failures omitted. Single timing measurements.',
             ha='center', fontsize=9)
    fig.tight_layout(rect=(0, .06, 1, .95))
    for extension in ('png', 'pdf'):
        fig.savefig(args.study / f'ACCURACY_RUNTIME_TRENDS.{extension}', dpi=180)


if __name__ == '__main__':
    main()
