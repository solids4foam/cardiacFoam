#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Trace all MPI clients at fixed numerical settings, with untraced parity controls."""
import argparse
import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path

from benchmark_propagation import X_MM, compress
from benchmark_work_precision import HERE
from verify_propagation_parity import strict_parity
from analyze_gpu_timeline import analyze


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--ranks', type=int, default=24)
    parser.add_argument('--resume', action='store_true')
    args = parser.parse_args()
    if args.output.exists() and not args.resume:
        parser.error('fresh output required')
    args.output.mkdir(parents=True, exist_ok=args.resume)
    records = []
    for fusion in ('off', 'on'):
        cases = {}
        for traced in (False, True):
            case = args.output / f'{fusion}-{"trace" if traced else "control"}'
            if args.resume and (case / 'result.json').exists():
                meta = json.loads((case / 'metadata.json').read_text())
                expected = {'ranks': args.ranks, 'dt': 25e-6, 'end': .055, 'substeps': 4,
                            'backend': 'cuda', 'coupling': 'godunov', 'integrator': 'rushLarsen',
                            'rush_larsen_fusion': fusion, 'nsys': traced}
                if any(meta.get(key) != value for key, value in expected.items()):
                    raise RuntimeError('completed timeline case does not match settings')
                library = Path(os.environ['FOAM_USER_LIBBIN']) / 'libionicModels.so'
                if meta['library_sha256'] != hashlib.sha256(library.read_bytes()).hexdigest():
                    raise RuntimeError('completed timeline case used a different library')
                for name, digest in meta['input_sha256'].items():
                    if hashlib.sha256((case / name).read_bytes()).hexdigest() != digest:
                        raise RuntimeError('completed timeline case inputs changed')
            if not (args.resume and (case / 'result.json').exists()):
                command = [sys.executable, str(HERE / 'run_accuracy_reference.py'),
                           '--output', str(case), '--model', 'TWorldcompactBatched',
                           '--backend', 'cuda', '--coupling', 'godunov',
                           '--integrator', 'rushLarsen', '--ranks', str(args.ranks),
                           '--dt', '.000025', '--substeps', '4', '--end', '.055',
                           '--snapshot-interval', '.011', '--probe-interval', '.000025',
                           '--interpolated-probes', '--probe-x-mm', *map(str, X_MM),
                           '--study-kind', 'work_precision', '--rush-larsen-fusion', fusion]
                if traced:
                    command.append('--nsys')
                with (args.output / (case.name + '.runner.log')).open('w') as log:
                    subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, check=True)
                compress(case)
            cases[traced] = case
            print('TIMELINE_CASE_COMPLETED', case.name, flush=True)
        parity = strict_parity(cases[False], cases[True])
        row = {'fusion': fusion, 'traced_output_parity': parity,
               'control_wall_seconds': json.loads((cases[False] / 'result.json').read_text())['wall_seconds'],
               'traced_wall_seconds': json.loads((cases[True] / 'result.json').read_text())['wall_seconds']}
        records.append(row)
        (args.output / 'timeline-results.json').write_text(json.dumps(records, indent=2) + '\n')
        if not parity['passed']:
            raise RuntimeError('trace changed solver outputs')
        row['timeline'] = analyze(cases[True])
        (args.output / 'timeline-results.json').write_text(json.dumps(records, indent=2) + '\n')
        print('TIMELINE_ANALYSIS_COMPLETED', fusion, flush=True)


if __name__ == '__main__':
    main()
