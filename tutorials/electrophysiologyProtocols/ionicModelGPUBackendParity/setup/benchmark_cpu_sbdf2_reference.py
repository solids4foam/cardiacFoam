#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Fine CPU SBDF2/RKF45 reference and separate candidate reanalysis."""
import argparse
import json
import subprocess
import sys
from pathlib import Path

from benchmark_propagation import END, X_MM, compress, differences, metrics, passes
from benchmark_work_precision import HERE, characterize


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--ranks', type=int, default=48)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('fresh output required')
    args.output.mkdir(parents=True)
    cases = []
    for dt in (0.5e-6, 0.25e-6):
        case = args.output / f'sbdf2-RKF45-dt{dt:g}'
        command = [sys.executable, str(HERE / 'run_accuracy_reference.py'),
                   '--output', str(case), '--model', 'TWorld', '--backend', 'host',
                   '--coupling', 'sbdf2', '--integrator', 'RKF45',
                   '--ranks', str(args.ranks), '--dt', str(dt), '--end', str(END),
                   '--mesh-shape', '350', '150', '1', '--study-kind', 'work_precision',
                   '--abs-tol', '1e-10', '--rel-tol', '1e-8',
                   '--snapshot-interval', '.011', '--probe-interval', '2e-6',
                   '--interpolated-probes', '--probe-x-mm', *map(str, X_MM)]
        with (args.output / (case.name + '.runner.log')).open('w') as log:
            subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, check=True)
        compress(case)
        cases.append(case)
        print('CPU_SBDF2_REFERENCE_COMPLETED', dt, flush=True)
    change = differences(metrics(cases[0]), metrics(cases[1]))
    accepted = passes(change) and all(metrics(c)['monotone_propagation'] for c in cases)
    reference = cases[1]
    (args.output / 'reference-validation.json').write_text(json.dumps({
        'primary_reference': str(reference), 'temporal_halving_passed': accepted,
        'halving_errors': change, 'ranks': args.ranks, 'mesh_shape': [350, 150, 1],
        'abs_tol': 1e-10, 'rel_tol': 1e-8, 'probe_interval_seconds': 2e-6,
        'scope': 'Same-mesh temporal reference. Prior spatial evidence used Godunov/RL; no new spatial convergence claim.'
    }, indent=2) + '\n')
    if not accepted:
        raise RuntimeError('CPU SBDF2 reference timestep-halving check failed')
    records = []
    reference_metrics = metrics(reference)
    root = args.output.parent
    for stage in ('gpu', 'ionic-controls', 'high-outer', 'coarse-ionic', 'cpu-rkf', 'boundary-rkf', 'cpu-selected'):
        source = root / stage / 'work-precision.json'
        if not source.exists():
            continue
        for old in json.loads(source.read_text())['records']:
            case = Path(old['case'])
            if not (case / 'result.json').exists():
                continue
            if any(r['case'] == str(case) for r in records):
                continue
            row = characterize(case, reference, allow_common_probe_times=True)
            measured = metrics(case)
            errors = differences(measured, reference_metrics)
            row.update(propagation=measured, propagation_errors=errors,
                       primary_reference=str(reference),
                       accepted_activation_cv_2_percent=passes(errors) and measured['monotone_propagation'])
            records.append(row)
    (args.output / 'candidate-errors.json').write_text(json.dumps({
        'reference': str(reference), 'records': records,
        'scope': 'Completed candidates at analysis time; refresh for later-completed sweeps.'
    }, indent=2) + '\n')


if __name__ == '__main__':
    main()
