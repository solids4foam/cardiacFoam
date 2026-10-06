#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Matched Rush–Larsen fusion timings, full-state parity and host phase diagnosis."""
import argparse
import hashlib
import json
import os
import statistics
import subprocess
import sys
from pathlib import Path

from benchmark_propagation import END, X_MM, compress
from benchmark_work_precision import HERE
from verify_propagation_parity import strict_parity


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--ranks', type=int, default=24)
    parser.add_argument('--previous-baseline', type=Path)
    parser.add_argument('--resume', action='store_true')
    parser.add_argument('--diagnostics-only', action='store_true')
    parser.add_argument('--unprofiled-root', type=Path)
    args = parser.parse_args()
    if args.diagnostics_only and not args.unprofiled_root:
        parser.error('diagnostics-only requires completed unprofiled cases')
    if args.output.exists() and not args.resume:
        parser.error('fresh output required')
    args.output.mkdir(parents=True, exist_ok=args.resume)
    results = {'numerical_settings': {'coupling': 'godunov', 'outer_dt_seconds': 25e-6,
               'substeps': 4, 'ionic_dt_seconds': 6.25e-6, 'end_seconds': END,
               'cells': 52500, 'ranks': args.ranks, 'physical_gpus': 1},
               'timing_scope': 'unprofiled full solver walltime, including output; profile runs separate',
               'pairs': [], 'profile_runs': []}

    def persist():
        (args.output / 'fusion-results.json').write_text(json.dumps(results, indent=2) + '\n')

    def run(name, fusion, backend='cuda', profile=False, scheme='godunov', end=END):
        case = args.output / name
        if args.resume and (case / 'result.json').exists():
            meta = json.loads((case / 'metadata.json').read_text())
            expected = {'backend': backend, 'coupling': scheme, 'integrator': 'rushLarsen',
                        'dt': 25e-6, 'substeps': 4, 'end': end, 'ranks': args.ranks,
                        'rush_larsen_fusion': fusion, 'cuda_detailed_profiling': profile}
            if any(meta.get(key) != value for key, value in expected.items()):
                raise RuntimeError('completed case does not match requested settings')
            library = Path(os.environ['FOAM_USER_LIBBIN']) / 'libionicModels.so'
            if meta['library_sha256'] != hashlib.sha256(library.read_bytes()).hexdigest():
                raise RuntimeError('completed case used a different ionic library')
            for name, digest in meta['input_sha256'].items():
                if hashlib.sha256((case / name).read_bytes()).hexdigest() != digest:
                    raise RuntimeError('completed case inputs changed')
            if not json.loads((case / 'result.json').read_text()).get('completed'):
                raise RuntimeError('case export is incomplete')
            print('RL_FUSION_CASE_REUSED', case.name, flush=True)
            return case
        command = [sys.executable, str(HERE / 'run_accuracy_reference.py'),
                   '--output', str(case), '--model', 'TWorldcompactBatched',
                   '--backend', backend, '--coupling', scheme, '--integrator', 'rushLarsen',
                   '--ranks', str(args.ranks), '--dt', '0.000025', '--substeps', '4',
                   '--end', str(end), '--snapshot-interval', str(.011 if end == END else end / 2),
                   '--probe-interval', '0.000025', '--interpolated-probes',
                   '--probe-x-mm', *map(str, X_MM), '--study-kind', 'work_precision',
                   '--rush-larsen-fusion', fusion]
        if profile:
            command.append('--cuda-detailed-profiling')
        with (args.output / (name + '.runner.log')).open('w') as log:
            subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, check=True)
        compress(case)
        print('RL_FUSION_CASE_COMPLETED', name, flush=True)
        return case

    # Alternate order to reduce chronological bias; don't mix profiled timings.
    orders = [] if args.diagnostics_only else [('off', 'on'), ('on', 'off'), ('off', 'on')]
    for pair, order in enumerate(orders):
        cases = {mode: run(f'pair{pair}-{mode}', mode) for mode in order}
        parity = strict_parity(cases['off'], cases['on'])
        row = {'pair': pair, 'order': order, 'parity': parity,
               'cases': {mode: str(case) for mode, case in cases.items()},
               'wall_seconds': {mode: json.loads((case / 'result.json').read_text())['wall_seconds']
                                for mode, case in cases.items()}}
        results['pairs'].append(row)
        persist()
        if not parity['passed']:
            raise RuntimeError('fusion changed full solver fields/states')
        if pair == 0 and args.previous_baseline:
            results['previous_build_parity'] = strict_parity(args.previous_baseline, cases['off'],
                                                          allow_library_difference=True)
            persist()
            if not results['previous_build_parity']['passed']:
                raise RuntimeError('unfused path differs from the original accuracy build')
    if args.diagnostics_only:
        baseline = args.unprofiled_root / 'pair0-off'
        fused = args.unprofiled_root / 'pair0-on'
    else:
        baseline = Path(results['pairs'][0]['cases']['off'])
        fused = Path(results['pairs'][0]['cases']['on'])
        cpu = run('cpu-matched', 'off', backend='host')
        results['cpu_parity'] = strict_parity(cpu, fused)
        results['cpu_wall_seconds'] = json.loads((cpu / 'result.json').read_text())['wall_seconds']
        persist()
        if not results['cpu_parity']['passed']:
            raise RuntimeError('CPU/fused GPU full solver parity failed')
        # The voltage-extrapolation branch needs a separate coupling parity check.
        sbdf_off = run('sbdf2-off', 'off', scheme='sbdf2', end=.004)
        sbdf_on = run('sbdf2-on', 'on', scheme='sbdf2', end=.004)
        results['sbdf2_parity'] = strict_parity(sbdf_off, sbdf_on)
        persist()
        if not results['sbdf2_parity']['passed']:
            raise RuntimeError('SBDF2 fusion parity failed')
    for mode in ('off', 'on'):
        case = run('profile-' + mode, mode, profile=True)
        evidence = json.loads((case / 'result.json').read_text())
        profiles = evidence['snapshots'][-1]['profiles']
        phases = sorted({name for rank in profiles for name in rank
                         if name.startswith('cardiac::ionic.cuda.')})
        if not phases and args.diagnostics_only:
            raise RuntimeError('detailed CUDA host phase instrumentation is absent')
        summary = {name: {'rank_seconds': [rank.get(name, {}).get('totalTime', 0) for rank in profiles],
                          'max_rank_seconds': max(rank.get(name, {}).get('totalTime', 0) for rank in profiles),
                          'median_rank_seconds': statistics.median(rank.get(name, {}).get('totalTime', 0)
                                                                   for rank in profiles)}
                   for name in phases}
        results['profile_runs'].append({'fusion': mode, 'case': str(case), 'host_phases': summary,
                                      'note': 'Submission excludes asynchronous execution. Blocking copies include waiting. Nested phases are not additive.'})
        check = strict_parity(fused if mode == 'on' else baseline, case,
                             allow_library_difference=args.diagnostics_only)
        results['profile_runs'][-1]['parity_with_unprofiled'] = check
        persist()
        if not check['passed']:
            raise RuntimeError('profiling changed solver output')
    if args.diagnostics_only:
        print('RL_FUSION_DIAGNOSTICS_COMPLETE', flush=True)
        return
    times = {mode: [pair['wall_seconds'][mode] for pair in results['pairs']] for mode in ('off', 'on')}
    results['median_wall_seconds'] = {mode: statistics.median(values) for mode, values in times.items()}
    results['paired_reduction_percent'] = [100 * (1 - pair['wall_seconds']['on'] / pair['wall_seconds']['off'])
                                          for pair in results['pairs']]
    results['median_wall_reduction_percent'] = 100 * (1 - results['median_wall_seconds']['on'] /
                                                     results['median_wall_seconds']['off'])
    persist()
    print('RL_FUSION_BENCHMARK_COMPLETE', results['median_wall_seconds'], flush=True)


if __name__ == '__main__':
    main()
