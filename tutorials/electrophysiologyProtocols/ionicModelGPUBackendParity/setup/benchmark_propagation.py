#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Activation/CV convergence and work-precision study over a common 55 ms horizon."""
import argparse
import fcntl
import gzip
import json
import math
from pathlib import Path
import re
import shutil
import subprocess
import sys
import numpy as np
from benchmark_work_precision import HERE, characterize, write_report
from compare_spatial_references import events
from convergence_metrics import activation_change_percent

X_MM=np.array([2.05,3.05,5.05,8.05,10.05,13.05,16.05,18.05])
REQUIRED_ACTIVATION=np.flatnonzero(X_MM>=5.05)
END=.055
REFERENCE_CASES={'h0':((175,75,1),5e-7),'h1':((350,150,1),5e-7),
    'h2':((700,300,1),5e-7),'h2-halfdt':((700,300,1),2.5e-7)}


def quantities(activation):
    if len(activation)!=len(X_MM):raise ValueError('unexpected propagation probe count')
    segments=[]
    for i,(a,b) in enumerate(zip(activation,activation[1:])):
        segments.append(float((X_MM[i+1]-X_MM[i])/1000/(b-a)) if a is not None and b is not None and b>a else None)
    bulk=np.flatnonzero((X_MM>=5.05)&(X_MM<=16.05))
    fit=None;residual=None
    if all(activation[i] is not None for i in bulk):
        x=X_MM[bulk]/1000;t=np.array([activation[i] for i in bulk])
        slope,intercept=np.polyfit(x,t,1)
        if slope>0:
            fit=float(1/slope);residual=float(np.sqrt(np.mean((t-(slope*x+intercept))**2)))
    return {'activation_seconds':activation,'segment_cv_m_per_s':segments,
        'bulk_fit_cv_m_per_s':fit,'bulk_fit_time_rms_seconds':residual,
        'required_events_complete':all(activation[i] is not None for i in REQUIRED_ACTIVATION),
        'all_diagnostic_events_complete':all(x is not None for x in activation),
        'monotone_propagation':all(x is not None for x in segments[2:])}


def metrics(case):
    paths=list((case/'postProcessing/spatialVmProbes').rglob('Vm'))
    if len(paths)!=1:raise ValueError('one interpolated Vm probe segment required')
    values=np.loadtxt(paths[0],comments='#',ndmin=2)
    positions=[np.fromstring(x,sep=' ') for x in re.findall(r'^# Probe \d+ \(([^\n]+)\)',paths[0].read_text(),re.M)]
    expected=np.column_stack((X_MM/1000,np.full(len(X_MM),.00125),np.full(len(X_MM),.0005)))
    if np.array(positions).shape!=expected.shape or not np.allclose(positions,expected,atol=1e-12,rtol=0):raise ValueError('propagation probe geometry differs')
    if not np.isfinite(values).all():raise ValueError('nonfinite propagation trace')
    out=quantities(events(values))
    out['sampling_sensitivity']={str(stride):differences(quantities(events(values[::stride])),out) for stride in (2,4)}
    return out


def relative(a,b):
    return float(100*abs(a-b)/b) if a is not None and b is not None and b>0 else None


def differences(a,b):
    return {'activation_percent':activation_change_percent(a['activation_seconds'],b['activation_seconds']),
        'bulk_cv_percent':relative(a['bulk_fit_cv_m_per_s'],b['bulk_fit_cv_m_per_s']),
        'segment_cv_percent':[relative(x,y) for x,y in zip(a['segment_cv_m_per_s'],b['segment_cv_m_per_s'])]}


def passes(change):
    required=[change['activation_percent'][i] for i in REQUIRED_ACTIVATION]+[change['bulk_cv_percent']]+change['segment_cv_percent'][2:6]
    return all(x is not None and x<=2 for x in required)


def validate_reference_pair(a,b):
    ma=json.loads((a/'metadata.json').read_text());mb=json.loads((b/'metadata.json').read_text())
    for key in ('model','backend','end','coupling','integrator','substeps','diffusion_ddt','diffusion_algorithm','library_sha256','probe_x_mm'):
        if ma[key]!=mb[key]:raise ValueError('reference mismatch: '+key)
    for name in ('constant/electroProperties','system/fvSchemes','system/fvSolution'):
        if (a/name).read_bytes()!=(b/name).read_bytes():raise ValueError('reference physics differs: '+name)
    def geometry(case,meta):
        shape='('+' '.join(map(str,meta['mesh_shape']))+')'
        text=(case/'system/blockMeshDict').read_text()
        if text.count(shape)!=1:raise ValueError('mesh shape not found')
        return text.replace(shape,'(RESOLUTION)',1)
    if geometry(a,ma)!=geometry(b,mb):raise ValueError('reference geometry differs')


def summarize(root):
    with (root/'.propagation-ledger.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        rows=[]
        for name in REFERENCE_CASES:
            case=root/name;row={'case':name,'status':'not_exported'}
            if (case/'result.json').exists():
                result=json.loads((case/'result.json').read_text())
                if result.get('completed'):
                    row.update(status='completed',wall_seconds=result['wall_seconds'],**metrics(case))
            rows.append(row)
        checks=[]
        for a,b,kind in [('h0','h1','spatial'),('h1','h2','spatial'),('h2','h2-halfdt','temporal')]:
            ra=next(r for r in rows if r['case']==a);rb=next(r for r in rows if r['case']==b)
            if ra['status']==rb['status']=='completed':
                validate_reference_pair(root/a,root/b)
                change=differences(ra,rb)
                checks.append({'a':a,'b':b,'kind':kind,**change,'passes_2_percent':passes(change)})
        accepted=len(checks)==3 and checks[1]['passes_2_percent'] and checks[2]['passes_2_percent'] and all(r.get('monotone_propagation') for r in rows[1:])
        data={'end_seconds':END,'probe_x_mm':X_MM.tolist(),'cases':rows,'checks':checks,
            'reference_converged_for_activation_and_cv':accepted,'acceptance_percent':2,
            'required_activation_probe_x_mm':X_MM[REQUIRED_ACTIVATION].tolist(),
            'diagnostic_only_probe_x_mm':X_MM[:2].tolist(),
            'acceptance_scope':'User excludes near-stimulus spatial convergence; 2% applies to downstream activation from5.05mm and centralCV. Near-source results retained.',
            'required_cv':'Linear fit t(x) at 5.05–16.05 mm and all four segments in that interval. Apparent axial CV; near-stimulus/end segments diagnostic.'}
        (root/'propagation-convergence.json').write_text(json.dumps(data,indent=2)+'\n')
        lines=['# Activation and conduction-velocity convergence','',
            '55 ms; TWorld; fixed physical interpolated probes outside the stimulus.',
            'Godunov/Rush–Larsen reference, dt 0.5 µs; finest-grid halving to 0.25 µs.',
            'Accept ≤2% downstream activation (5.05–18.05 mm), bulk fitted CV and four central segment CVs. Near-source probes diagnostic only, per user.', '',
            '| Case | State | Wall (s) | Bulk CV (m/s) | Activation times (ms) |','|---|---|---:|---:|---|']
        for r in rows:
            wall=f"{r['wall_seconds']:.3f}" if 'wall_seconds' in r else '—'
            cv=f"{r['bulk_fit_cv_m_per_s']:.6g}" if r.get('bulk_fit_cv_m_per_s') is not None else 'unavailable'
            times=', '.join(f'{x*1000:.6g}' if x is not None else 'unavailable' for x in r.get('activation_seconds',[])) or 'pending'
            lines.append(f"| {r['case']} | {r['status']} | {wall} | {cv} | {times} |")
        lines+=['','| Check | Maximum downstream activation change (%) | Bulk CV change (%) | Pass |','|---|---:|---:|---|']
        for r in checks:
            at=max((r['activation_percent'][i] for i in REQUIRED_ACTIVATION if r['activation_percent'][i] is not None),default=None)
            lines.append(f"| {r['a']} → {r['b']} | {at} | {r['bulk_cv_percent']} | {r['passes_2_percent']} |")
        lines+=['',f'Joint reference accepted: **{accepted}**.',
            'Missing events never count as zero error. JSON includes segment CV, fit residuals and 20/40/80 µs sampling sensitivity.',
            'Mesh differences include the cell-centre stimulus-box discretization. No APD study is included.']
        (root/'PROPAGATION_RESULTS.md').write_text('\n'.join(lines)+'\n')
        return data


def compress(case):
    log=case/'log.cardiacFoam'
    if log.exists():
        with log.open('rb') as src,gzip.open(case/'log.cardiacFoam.gz','wb') as dst:shutil.copyfileobj(src,dst)
        log.unlink()


def run_case(output,ranks,backend,method,scheme,dt,n,shape=None,scout=False,log=None,end_seconds=None):
    duration=2e-5 if scout else (END if end_seconds is None else end_seconds)
    interval=2e-5 if scout else (.011 if end_seconds is None else end_seconds/2)
    probe_interval=math.ceil(2e-5/dt-1e-10)*dt
    command=[sys.executable,str(HERE/'run_accuracy_reference.py'),'--output',str(output),
        '--study-kind','work_precision','--interpolated-probes','--probe-x-mm',*map(str,X_MM),
        '--ranks',str(ranks),'--backend',backend,'--model','TWorld' if method=='RKF45' else 'TWorldcompactBatched',
        '--coupling',scheme,'--integrator',method,'--dt',str(dt),'--substeps',str(n),
        '--end',str(duration),'--snapshot-interval',str(interval),'--probe-interval',str(probe_interval),
        '--abs-tol','1e-8','--rel-tol','1e-6']
    if shape:command+=['--mesh-shape',*map(str,shape)]
    return subprocess.run(command,stdout=log,stderr=subprocess.STDOUT).returncode


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--stage',choices=('scout','reference','cpu','gpu','gpu-fast','cpu-selected'),required=True)
    p.add_argument('--reference-backend',choices=('host','cuda','auto'),default='host')
    p.add_argument('--allow-pending-reference',action='store_true',help='CPU RKF45 may compute against completed h1 while final reference validation runs')
    p.add_argument('--ranks',type=int,default=48)
    a=p.parse_args();root=a.output.parent
    if a.allow_pending_reference and a.stage!='cpu':p.error('pending-reference execution is limited to CPU RKF45')
    if a.output.exists():p.error('fresh output required')
    if a.stage in ('scout','reference'):
        shape,dt=((350,150,1),5e-7) if a.stage=='scout' else REFERENCE_CASES[a.output.name]
        backend=a.reference_backend
        if backend=='auto':backend=json.loads((root/'parity'/'backend-parity.json').read_text())['selected_reference_backend']
        if run_case(a.output,a.ranks,backend,'rushLarsen','godunov',dt,1,shape,scout=a.stage=='scout'):raise RuntimeError('propagation reference/scout failed')
        if a.stage=='scout':
            (a.output/'scout-propagation-metrics.json').write_text(json.dumps(metrics(a.output),indent=2)+'\n')
        if a.stage=='reference':summarize(root)
        compress(a.output);return
    a.output.mkdir(parents=True);reference=root/'h1';convergence=summarize(root)
    if a.allow_pending_reference and not (reference/'result.json').exists():raise RuntimeError('completed medium reference required')
    if not convergence['reference_converged_for_activation_and_cv'] and not a.allow_pending_reference:
        (a.output/'REFERENCE_NOT_CONVERGED.md').write_text('Reference does not yet pass the activation/CV spatial-plus-temporal 2% criterion. Candidate runs were not launched; review propagation-convergence.json.\n')
        raise RuntimeError('activation/CV reference needs refinement before screening')
    backend='cuda' if a.stage in ('gpu','gpu-fast') else 'host'
    # Target two promising pilot configurations; the main matrix keeps ODE dt fixed.
    if a.stage=='gpu-fast':
        configs=[('godunov',method,2e-5,5) for method in ('euler','rushLarsen')]
    elif a.stage=='gpu':
        configs=[(scheme,method,dt,n) for scheme in ('godunov','sbdf2')
            for dt,n in ((2e-6,1),(1e-5,5),(2e-5,10)) for method in ('euler','rushLarsen')]
    elif a.stage=='cpu':
        configs=[(scheme,'RKF45',dt,1) for scheme in ('godunov','sbdf2') for dt in (2e-6,1e-5,2e-5)]
    else:
        candidates=json.loads((root/'gpu'/'work-precision.json').read_text())['records']
        selected={}
        for r in candidates:
            if not r.get('accepted_activation_cv_2_percent'):continue
            key=(r['coupling'],r['integrator'])
            if key not in selected or r['wall_seconds']<selected[key]['wall_seconds']:selected[key]=r
        configs=[(r['coupling'],r['integrator'],r['dt_seconds'],r['substeps']) for r in selected.values()]
    (a.output/'manifest.json').write_text(json.dumps({'ranks':a.ranks,'configs':configs,'physical_gpus':int(backend=='cuda'),'reference':str(reference),'end_seconds':END,'probe_x_mm':X_MM.tolist(),'reference_acceptance_pending_at_start':not convergence['reference_converged_for_activation_and_cv']},indent=2)+'\n')
    records=[]
    for i,(scheme,method,dt,n) in enumerate(configs):
        case=a.output/f'{i:02d}-{scheme}-{method}-dt{dt:g}-n{n}'
        records.append({'case':str(case),'status':'running'})
        write_report(a.output,records,reference=reference,end_seconds=END)
        with (a.output/f'runner-{i:02d}.log').open('w') as log:
            code=run_case(case,a.ranks,backend,method,scheme,dt,n,log=log)
        if code:records[-1].update(status='failed',returncode=code,reason=(a.output/f'runner-{i:02d}.log').read_text()[-2500:])
        else:
            try:
                convergence=summarize(root)
                row=characterize(case,reference=reference,allow_common_probe_times=True);m=metrics(case);change=differences(m,metrics(reference))
                row.update(propagation=m,propagation_errors=change,
                    reference_converged_for_activation_and_cv=convergence['reference_converged_for_activation_and_cv'],
                    accepted_activation_cv_2_percent=convergence['reference_converged_for_activation_and_cv'] and passes(change) and m['monotone_propagation'])
                records[-1]=row
                if a.stage=='cpu-selected':
                    match=next(r for r in selected.values() if (r['coupling'],r['integrator'],r['dt_seconds'],r['substeps'])==(scheme,method,dt,n))
                    from verify_propagation_parity import strict_parity
                    row['selected_gpu_case']=match['case']
                    row['long_backend_spot_check']=strict_parity(case,Path(match['case']))
                    if not row['long_backend_spot_check']['passed']:
                        row['accepted_activation_cv_2_percent']=False
                        raise RuntimeError('selected long CPU/GPU parity check failed')
            except Exception as error:records[-1].update(status='analysis_failed',reason=str(error))
        write_report(a.output,records,reference=reference,end_seconds=END)
        compress(case)
        lines=['# Activation/CV work-precision results','', '55 ms; reference convergence status in propagation-convergence.json.', '',
            '| Case | Wall (s) | Bulk CV (m/s) | Max downstream activation error (%) | Bulk CV error (%) | Accepted |','|---|---:|---:|---:|---:|---|']
        for r in records:
            if 'propagation' not in r:lines.append(f"| {Path(r['case']).name} | — | — | — | — | {r.get('status')} |");continue
            at=max((r['propagation_errors']['activation_percent'][i] for i in REQUIRED_ACTIVATION if r['propagation_errors']['activation_percent'][i] is not None),default=None)
            lines.append(f"| {Path(r['case']).name} | {r['wall_seconds']:.3f} | {r['propagation']['bulk_fit_cv_m_per_s']} | {at} | {r['propagation_errors']['bulk_cv_percent']} | {r['accepted_activation_cv_2_percent']} |")
        (a.output/'ACTIVATION_CV_RESULTS.md').write_text('\n'.join(lines)+'\n')
        print('PROPAGATION_CANDIDATE',case.name,records[-1].get('status','completed'),flush=True)
    if a.stage=='gpu-fast':
        # The scheduler runs this only after the main GPU writer has finished.
        main_report=root/'gpu'/'work-precision.json'
        prior=json.loads(main_report.read_text())['records']
        (a.output/'supplement-merged.json').write_text(json.dumps({'main_cases':len(prior),'supplement_cases':len(records)},indent=2)+'\n')
        write_report(root/'gpu',prior+records,reference=reference,end_seconds=END)


if __name__=='__main__':main()
