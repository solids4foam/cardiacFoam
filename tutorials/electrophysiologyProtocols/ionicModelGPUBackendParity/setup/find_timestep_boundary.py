#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Increase outer dt until the first accuracy/stability rejection, then refine once."""
import argparse
import json
import math
import re
from pathlib import Path
from benchmark_propagation import run_case, metrics, differences, passes, compress, summarize, END
from benchmark_work_precision import characterize, write_report

LADDER=[2e-6,1e-5,2e-5,4e-5,1e-4,2e-4,5e-4,1e-3]
BETWEEN=[5e-6,1.25e-5,2.5e-5,5e-5,1.25e-4,2.5e-4]


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--backend',choices=('cuda','host'),required=True);p.add_argument('--ranks',type=int,default=24)
    a=p.parse_args();root=a.output.parent;reference=root/'h1'
    if a.output.exists():p.error('fresh output required')
    if not summarize(root)['reference_converged_for_activation_and_cv']:raise RuntimeError('reference must pass before dt search')
    a.output.mkdir(parents=True)
    destination=root/('gpu' if a.backend=='cuda' else 'cpu-rkf')
    original=json.loads((destination/'work-precision.json').read_text())['records']
    normalized=[]
    for r in original:
        item=dict(r);metadata=Path(r['case'])/'metadata.json'
        if not item.get('coupling') and metadata.exists():
            m=json.loads(metadata.read_text());item.update(coupling=m['coupling'],integrator=m['integrator'],dt_seconds=m['dt'],ode_dt_seconds=m['ode_dt_seconds'])
        normalized.append(item)
    records=[];boundaries=[];ref_metrics=metrics(reference)
    methods=('euler','rushLarsen') if a.backend=='cuda' else ('RKF45',)
    for scheme in ('godunov','sbdf2'):
        for method in methods:
            base=[r for r in normalized if r.get('coupling')==scheme and r.get('integrator')==method]
            # Use fixed ODE-step controls, not the additional larger-inner-step pilot.
            if method!='RKF45':base=[r for r in base if abs(r['ode_dt_seconds']-2e-6)<1e-14]
            accepted=[r for r in base if r.get('accepted_activation_cv_2_percent')]
            if not accepted:
                boundaries.append({'coupling':scheme,'method':method,'status':'no accepted starting point; needs lower-dt investigation'});continue
            low=max(r['dt_seconds'] for r in accepted)
            rejected=[r['dt_seconds'] for r in base if r['dt_seconds']>low and not r.get('accepted_activation_cv_2_percent')]
            high=min(rejected) if rejected else None
            def trial(dt):
                n=1 if method=='RKF45' else math.ceil(dt/2e-6-1e-10)
                case=a.output/f'{scheme}-{method}-dt{dt:g}-n{n}'
                with (a.output/(case.name+'.runner.log')).open('w') as log:
                    code=run_case(case,a.ranks,a.backend,method,scheme,dt,n,log=log)
                row={'case':str(case),'coupling':scheme,'integrator':method,'dt_seconds':dt,'status':'failed','accepted_activation_cv_2_percent':False}
                if code:
                    row.update(returncode=code,reason=(a.output/(case.name+'.runner.log')).read_text()[-2000:])
                    solver_log=case/'log.cardiacFoam'
                    text=solver_log.read_text() if solver_log.exists() else ''
                    if not re.search(r'(?i)\bnan\b|\binf\b|nonfinite',text):
                        (a.output/'execution-block.json').write_text(json.dumps(row,indent=2)+'\n')
                        raise RuntimeError('unclassified execution failure; not an accuracy/stability boundary')
                else:
                    try:
                        row=characterize(case,reference,allow_common_probe_times=True);m=metrics(case);change=differences(m,ref_metrics)
                        row.update(propagation=m,propagation_errors=change,reference_converged_for_activation_and_cv=True,
                            accepted_activation_cv_2_percent=passes(change) and m['monotone_propagation'])
                    except Exception as error:row.update(status='analysis_failed',reason=str(error))
                records.append(row);compress(case)
                write_report(a.output,records,reference=reference,end_seconds=END)
                print('DT_BOUNDARY_TRIAL',scheme,method,dt,row['accepted_activation_cv_2_percent'],flush=True)
                return row['accepted_activation_cv_2_percent']
            if high is None:
                for dt in LADDER:
                    if dt<=low:continue
                    if trial(dt):low=dt
                    else:high=dt;break
            if high is not None:
                middle=[dt for dt in BETWEEN if low<dt<high]
                if middle:
                    dt=min(middle,key=lambda x:abs(x-(low+high)/2))
                    if trial(dt):low=dt
                    else:high=dt
            boundaries.append({'coupling':scheme,'method':method,'largest_tested_accepted_dt_seconds':low,
                'first_tested_rejected_dt_seconds':high,'status':'bracketed' if high else 'passed through configured ceiling; no failure found'})
            (a.output/'timestep-boundaries.json').write_text(json.dumps({'boundaries':boundaries,'scope':'Tested safe interval, not proof of a global monotone stability/accuracy boundary.'},indent=2)+'\n')
    (a.output/'timestep-boundaries.json').write_text(json.dumps({'boundaries':boundaries},indent=2)+'\n')
    # No other writer is active for this backend; retain all attempted settings.
    write_report(destination,original+records,reference=reference,end_seconds=END)


if __name__=='__main__':main()
