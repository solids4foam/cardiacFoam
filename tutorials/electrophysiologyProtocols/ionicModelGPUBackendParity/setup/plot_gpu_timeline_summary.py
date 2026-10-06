#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Plot exclusive current-wait components and device interval unions separately."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--study', type=Path, required=True)
    args = parser.parse_args()
    rows = json.loads((args.study / 'trace24/timeline-results.json').read_text())
    fig, axes = plt.subplots(1, 2, figsize=(14, 5))
    for i, row in enumerate(rows):
        timeline = row['timeline']
        wait = timeline['critical_rank_current_wait']
        parts = [wait['own_kernel_execution_inside_pre_copy_wait_seconds'],
                 wait['pre_copy_wait_without_own_kernel_seconds'],
                 wait['current_gpu_copy_seconds'], wait['after_copy_host_return_seconds']]
        left = 0
        for value, color, label in zip(parts, ['#2077b4', '#e8962c', '#149b6b', '#9a52a1'],
                ['Own kernels recorded active', 'Before copy, own kernels not active',
                 'Actual current copy', 'After copy, host return']):
            axes[0].barh(i, value, left=left, color=color, label=label if i == 0 else None)
            left += value
        active = timeline['any_gpu_busy_union_seconds']
        axes[1].barh(i, active, color='#2077b4', label='Some GPU activity' if i == 0 else None)
        axes[1].barh(i, timeline['gpu_idle_union_seconds'], left=active, color='#dddddd',
                     label='No recorded GPU activity' if i == 0 else None)
    for ax in axes:
        ax.set_yticks(range(len(rows)), ['Separate' if r['fusion'] == 'off' else 'Fused' for r in rows])
        ax.set_xlabel('Seconds in traced 11–55 ms interval')
        ax.grid(axis='x', alpha=.2)
        ax.set_axisbelow(True)
        ax.legend(loc='upper center', bbox_to_anchor=(.5, -.15), fontsize=8)
    axes[0].set_title('Critical-rank blocking current call')
    axes[1].set_title('Whole-device timeline (interval unions)')
    fig.suptitle('TWorld: transfer is tiny; waiting includes necessary work for shared GPU clients')
    fig.text(.5, .02,
             'Scopes differ between panels. Orange is not proven avoidable overhead. '
             'Tracing perturbs scheduling; GPU activity is not saturation.', ha='center', fontsize=9)
    fig.tight_layout(rect=(0, .12, 1, .95))
    for suffix in ('png', 'pdf'):
        fig.savefig(args.study / f'TIMELINE_SUMMARY.{suffix}', dpi=180)
    plt.close(fig)


if __name__ == '__main__':
    main()
