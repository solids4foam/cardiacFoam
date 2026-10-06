#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Correlate host current-copy waits with all-client CUDA execution timelines."""
import argparse
import bisect
import csv
import json
import sqlite3
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np


MASK = (1 << 24) - 1


def union(intervals):
    result = []
    for start, end in sorted(intervals):
        if end <= start:
            continue
        if result and start <= result[-1][1]:
            result[-1] = (result[-1][0], max(end, result[-1][1]))
        else:
            result.append((start, end))
    return result


class Intervals:
    def __init__(self, intervals):
        self.spans = union(intervals)
        self.ends = [end for start, end in self.spans]

    def overlap(self, start, end):
        total = 0
        i = bisect.bisect_right(self.ends, start)
        while i < len(self.spans) and self.spans[i][0] < end:
            a, b = self.spans[i]
            total += max(0, min(end, b) - max(start, a))
            i += 1
        return total


def distribution(values):
    values = np.asarray(values, dtype=float) / 1e6
    return {'count': len(values), 'mean_ms': float(values.mean()),
            'p50_ms': float(np.percentile(values, 50)),
            'p95_ms': float(np.percentile(values, 95)), 'max_ms': float(values.max())}


def analyze(case):
    case = Path(case)
    meta = json.loads((case / 'metadata.json').read_text())
    result = json.loads((case / 'result.json').read_text())
    steps = round(meta['end'] / meta['dt'])
    skipped = round(.011 / meta['dt'])
    per_step = meta['substeps'] + 1 if meta['rush_larsen_fusion'] == 'on' else 2 * meta['substeps'] + 2
    ranks = {int(pid): int(rank) for rank, pid in result['backend_evidence']['rank_pids'].items()}
    db = sqlite3.connect(f'file:{case / "trace.sqlite"}?mode=ro', uri=True)
    strings = dict(db.execute('SELECT id, value FROM StringIds'))
    api = {}
    for start, end, tid, corr, name in db.execute(
            'SELECT start,end,globalTid,correlationId,nameId FROM CUPTI_ACTIVITY_KIND_RUNTIME'):
        api[(tid & ~MASK, corr)] = {'start': start, 'end': end, 'name': strings[name]}
    kernels = defaultdict(list)
    for start, end, gpid, corr, name in db.execute(
            'SELECT start,end,globalPid,correlationId,demangledName FROM CUPTI_ACTIVITY_KIND_KERNEL'):
        pid = (gpid >> 24) & MASK
        if pid not in ranks:
            raise RuntimeError('unexpected GPU process: trace is not isolated to the allocated clients')
        launch = api.get((gpid, corr))
        if launch is None:
            raise RuntimeError('missing launch API correlation; cannot infer queue latency')
        kernels[pid].append({'start': start, 'end': end, 'name': strings[name],
                             'api_start': launch['start'], 'api_end': launch['end']})
    if set(kernels) != set(ranks):
        raise RuntimeError('CUDA trace does not represent every MPI rank')
    copies = []
    current = defaultdict(list)
    for start, end, gpid, corr, count, kind in db.execute(
            'SELECT start,end,globalPid,correlationId,bytes,copyKind FROM CUPTI_ACTIVITY_KIND_MEMCPY'):
        pid = (gpid >> 24) & MASK
        if pid not in ranks:
            continue
        call = api.get((gpid, corr))
        if call is None:
            raise RuntimeError('missing memory API correlation')
        row = {'pid': pid, 'start': start, 'end': end, 'bytes': count,
               'kind': kind, 'api_start': call['start'], 'api_end': call['end']}
        copies.append(row)
        row['api_name'] = call['name']
    db.close()
    # The normal exporter prunes processor mesh directories. Infer the local
    # current buffer size from the one D2H transfer repeated every outer step,
    # then independently require that the inferred local cell counts sum to N.
    cell_counts = {}
    for pid in ranks:
        sizes = Counter(c['bytes'] for c in copies if c['pid'] == pid and c['kind'] == 2)
        candidates = [count for count, frequency in sizes.items() if frequency == steps and count % 8 == 0]
        if len(candidates) != 1:
            raise RuntimeError('cannot uniquely identify one current D2H transfer per outer step')
        count = candidates[0]
        cell_counts[pid] = count // 8
        current[pid] = [c for c in copies if c['pid'] == pid and c['kind'] == 2 and c['bytes'] == count]
        if any('cudaMemcpy' not in c['api_name'] or 'Async' in c['api_name'] for c in current[pid]):
            raise RuntimeError('current download is not the expected synchronous API')
    if sum(cell_counts.values()) != meta['cells']:
        raise RuntimeError('inferred current buffers do not cover the complete mesh')
    for pid in ranks:
        kernels[pid].sort(key=lambda k: k['api_start'])
        current[pid].sort(key=lambda c: c['api_start'])
        if len(kernels[pid]) != steps * per_step:
            raise RuntimeError(f'incomplete rank kernel trace: {ranks[pid]} {len(kernels[pid])} != {steps * per_step}')
        if len(current[pid]) != steps:
            raise RuntimeError(f'current-copy count mismatch for rank {ranks[pid]}: {len(current[pid])} != {steps}')
    first = min(kernels[pid][skipped * per_step]['api_start'] for pid in ranks)
    last = max(current[pid][-1]['api_end'] for pid in ranks)
    kernel_intervals = Intervals((k['start'], k['end']) for ks in kernels.values() for k in ks)
    all_device = Intervals([(k['start'], k['end']) for ks in kernels.values() for k in ks]
                           + [(c['start'], c['end']) for c in copies])
    memory_intervals = Intervals((c['start'], c['end']) for c in copies)
    span = last - first
    rank_rows = []
    queue = []
    first_queue = []
    kernel_seconds = defaultdict(float)
    late_kernels = []
    for pid, rank in sorted(ranks.items(), key=lambda p: p[1]):
        own = Intervals((k['start'], k['end']) for k in kernels[pid])
        waits = current[pid][skipped:]
        metrics = defaultdict(float)
        for copy in waits:
            a, b = copy['api_start'], copy['api_end']
            # Do not hide clock/correlation errors by clipping contradictory events.
            if copy['start'] < a or copy['end'] > b:
                raise RuntimeError('copy is outside correlated synchronous API interval')
            metrics['host_current_wait_seconds'] += (b - a) / 1e9
            metrics['pre_copy_wait_seconds'] += (copy['start'] - a) / 1e9
            metrics['current_gpu_copy_seconds'] += (copy['end'] - copy['start']) / 1e9
            metrics['after_copy_host_return_seconds'] += (b - copy['end']) / 1e9
            metrics['own_kernel_execution_inside_pre_copy_wait_seconds'] += own.overlap(a, copy['start']) / 1e9
            metrics['any_gpu_activity_inside_pre_copy_wait_seconds'] += all_device.overlap(a, copy['start']) / 1e9
        for i, k in enumerate(kernels[pid][skipped * per_step:]):
            queued = max(0, k['start'] - k['api_end'])
            queue.append(queued)
            if i % per_step == 0:
                first_queue.append(queued)
            kernel_seconds[k['name']] += (k['end'] - k['start']) / 1e9
            late_kernels.append(k)
        metrics['pre_copy_wait_without_own_kernel_seconds'] = (
            metrics['pre_copy_wait_seconds'] - metrics['own_kernel_execution_inside_pre_copy_wait_seconds'])
        rank_rows.append({'rank': rank, 'pid': pid, 'current_copies': len(waits), **metrics})
    critical = max(rank_rows, key=lambda r: r['host_current_wait_seconds'])
    data = {'case': str(case), 'fusion': meta['rush_larsen_fusion'],
            'trace_completeness': {'ranks': len(ranks), 'steps_per_rank': steps,
                                   'kernels': sum(map(len, kernels.values())),
                                   'expected_kernels': meta['ranks'] * steps * per_step,
                                   'current_downloads': sum(map(len, current.values()))},
            'physical_interval_seconds': [.011, meta['end']],
            'wall_interval_seconds': span / 1e9,
            'kernel_busy_union_seconds': kernel_intervals.overlap(first, last) / 1e9,
            'memory_busy_union_seconds': memory_intervals.overlap(first, last) / 1e9,
            'any_gpu_busy_union_seconds': all_device.overlap(first, last) / 1e9,
            'gpu_idle_union_seconds': (span - all_device.overlap(first, last)) / 1e9,
            'kernel_duration_sum_seconds': sum(kernel_seconds.values()),
            'kernel_duration_by_name_seconds': dict(kernel_seconds),
            'kernel_queue_latency': distribution(queue),
            'first_kernel_queue_latency': distribution(first_queue),
            'critical_rank_current_wait': critical, 'rank_current_waits': rank_rows,
            'interpretation': 'GPU busy means some activity, not saturation. Queue latency includes stream dependencies and scheduling. First kernel has no previous outer-step work pending in its own stream. Own-kernel and any-device overlaps are not additive. Pre-copy residual is not proven MPS-only queueing. Trace overhead is measured separately.'}
    (case / 'timeline-analysis.json').write_text(json.dumps(data, indent=2) + '\n')
    with (case / 'rank-current-waits.csv').open('w') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rank_rows[0]))
        writer.writeheader()
        writer.writerows(rank_rows)
    plot(case, kernels, current, ranks, first, min(last, first + 50_000_000), per_step)
    return data


def plot(case, kernels, current, ranks, first, last, per_step):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch
    fig, ax = plt.subplots(figsize=(14, 10))
    for pid, rank in ranks.items():
        def span(a, b):
            return ((max(a, first) - first) / 1e6, (min(b, last) - max(a, first)) / 1e6)
        waits = [span(c['api_start'], c['api_end']) for c in current[pid]
                 if c['api_end'] > first and c['api_start'] < last]
        ax.broken_barh(waits, (rank - .4, .8), facecolors='#dddddd')
        groups = defaultdict(list)
        for i, k in enumerate(kernels[pid]):
            if k['end'] <= first or k['start'] >= last:
                continue
            position = i % per_step
            category = 'final current' if position >= per_step - (1 if per_step == 5 else 2) else (
                'RL update' if per_step == 10 and position % 2 else 'RHS / fused advance')
            groups[category].append(span(k['start'], k['end']))
        for category, intervals in groups.items():
            color = {'final current': '#9a52a1', 'RL update': '#e8962c', 'RHS / fused advance': '#2077b4'}[category]
            ax.broken_barh(intervals, (rank - .22, .44), facecolors=color)
        copies = [span(c['start'], c['end']) for c in current[pid]
                  if c['end'] > first and c['start'] < last]
        ax.broken_barh(copies, (rank - .3, .6), facecolors='#149b6b')
    ax.set_yticks(range(len(ranks)))
    ax.set_ylabel('MPI rank')
    ax.set_xlabel('Wall time from first post-11 ms kernel submission (ms)')
    ax.set_xlim(0, (last - first) / 1e6)
    ax.set_title(f'{case.name}: all-client CUDA timeline; gray = CPU current-copy wait')
    ax.grid(axis='x', alpha=.2)
    ax.legend(handles=[Patch(color=c, label=l) for c, l in [('#dddddd', 'CPU wait'),
              ('#2077b4', 'GPU RHS / fused advance'), ('#e8962c', 'GPU RL update'),
              ('#9a52a1', 'GPU final current'), ('#149b6b', 'GPU current copy')]], loc='upper right')
    fig.tight_layout()
    for suffix in ('png', 'pdf'):
        fig.savefig(case / f'timeline-window.{suffix}', dpi=180)
    plt.close(fig)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', type=Path)
    analyze(parser.parse_args().case)
