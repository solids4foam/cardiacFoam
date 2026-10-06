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


def configurations(outer_steps=None, ionic_steps=(1e-6, 4e-6)):
    pairs = ([(scheme, dt) for scheme in ('godunov', 'sbdf2') for dt in outer_steps]
             if outer_steps else [('godunov', 40e-6), ('godunov', 50e-6), ('sbdf2', 40e-6)])
    for scheme, dt in pairs:
        for method in ('euler', 'rushLarsen'):
            for ionic_ceiling in ionic_steps:
                yield scheme, method, dt, math.ceil(dt / ionic_ceiling - 1e-10)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--ranks', type=int, default=24)
    parser.add_argument('--outer-dt-us', type=float, nargs='+')
    parser.add_argument('--ionic-step-us', type=float, nargs='+', default=[1, 4])
    args = parser.parse_args()
    root = args.output.parent
    if args.output.exists():
        parser.error('fresh output required')
    if not summarize(root)['reference_converged_for_activation_and_cv']:
        raise RuntimeError('reference acceptance required')
    reference = root / 'h1'
    reference_metrics = metrics(reference)
    if any(not math.isfinite(v) or v <= 0 for v in (args.outer_dt_us or []) + args.ionic_step_us):
        parser.error('timesteps must be finite and positive')
    configs = list(configurations(
        [v * 1e-6 for v in args.outer_dt_us] if args.outer_dt_us else None,
        [v * 1e-6 for v in args.ionic_step_us]))
    existing = []
    for stage in ('gpu', 'ionic-controls', 'high-outer'):
        prior = root / stage / 'work-precision.json'
        if prior.exists():
            existing.extend(json.loads(prior.read_text())['records'])
    reused = []
    pending = []
    for scheme, method, dt, n in configs:
        matches = [r for r in existing if r.get('coupling') == scheme
                   and r.get('integrator') == method and r.get('substeps') == n
                   and r.get('backend') == 'cuda' and r.get('ranks') == args.ranks
                   and abs(r.get('dt_seconds', 0) - dt) < 1e-14
                   and r.get('finite_saved_outputs_and_completed')]
        if matches:
            reused.append(matches[0])
        else:
            pending.append((scheme, method, dt, n))
    args.output.mkdir(parents=True)
    (args.output / 'manifest.json').write_text(json.dumps({
        'study': 'accuracy; frozen core implementation',
        'configs': pending, 'reused_cases': [r['case'] for r in reused],
        'ranks': args.ranks, 'physical_gpus': 1,
        'end_seconds': END, 'reference': str(reference),
        'comparison': 'Outer/ionic timestep sweep continues after accuracy rejection; numerical failures recorded.'
    }, indent=2) + '\n')
    records = list(reused)
    for scheme, method, dt, n in pending:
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
