#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Separate outer-step and ionic-step errors near measured accuracy limits."""
import argparse
import json
import math
import re
from pathlib import Path

from benchmark_propagation import END, compress, differences, metrics, passes, run_case, summarize
from benchmark_work_precision import characterize, write_report


def configurations():
    for scheme, dt in [('godunov', 40e-6), ('godunov', 50e-6), ('sbdf2', 40e-6)]:
        for method in ('euler', 'rushLarsen'):
            for ionic_ceiling in (1e-6, 4e-6):
                yield scheme, method, dt, math.ceil(dt / ionic_ceiling - 1e-10)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--ranks', type=int, default=24)
    args = parser.parse_args()
    root = args.output.parent
    if args.output.exists():
        parser.error('fresh output required')
    if not summarize(root)['reference_converged_for_activation_and_cv']:
        raise RuntimeError('reference acceptance required')
    reference = root / 'h1'
    reference_metrics = metrics(reference)
    configs = list(configurations())
    args.output.mkdir(parents=True)
    (args.output / 'manifest.json').write_text(json.dumps({
        'study': 'accuracy; frozen core implementation',
        'configs': configs, 'ranks': args.ranks, 'physical_gpus': 1,
        'end_seconds': END, 'reference': str(reference),
        'comparison': 'Reuse existing approximately 2 us ionic-step cases; test 1/4 us ceilings.'
    }, indent=2) + '\n')
    records = []
    for scheme, method, dt, n in configs:
        case = args.output / f'{scheme}-{method}-dt{dt:g}-n{n}'
        runner_log = args.output / (case.name + '.runner.log')
        with runner_log.open('w') as log:
            code = run_case(case, args.ranks, 'cuda', method, scheme, dt, n, log=log)
        if code:
            row = {'case': str(case), 'coupling': scheme, 'integrator': method,
                   'dt_seconds': dt, 'substeps': n, 'ode_dt_seconds': dt / n,
                   'status': 'failed', 'returncode': code,
                   'accepted_activation_cv_2_percent': False,
                   'reason': runner_log.read_text()[-2000:]}
            solver_log = case / 'log.cardiacFoam'
            evidence = solver_log.read_text() if solver_log.exists() else ''
            if not re.search(r'(?i)\bnan\b|\binf\b|nonfinite', evidence):
                (args.output / 'execution-block.json').write_text(json.dumps(row, indent=2) + '\n')
                raise RuntimeError('unclassified execution failure; not a numerical rejection')
        else:
            row = characterize(case, reference, allow_common_probe_times=True)
            measured = metrics(case)
            errors = differences(measured, reference_metrics)
            row.update(propagation=measured, propagation_errors=errors,
                       reference_converged_for_activation_and_cv=True,
                       accepted_activation_cv_2_percent=passes(errors) and measured['monotone_propagation'])
        records.append(row)
        compress(case)
        write_report(args.output, records, reference=reference, end_seconds=END)
        print('IONIC_CONTROL_TRIAL', scheme, method, dt, n,
              row['accepted_activation_cv_2_percent'], flush=True)


if __name__ == '__main__':
    main()
