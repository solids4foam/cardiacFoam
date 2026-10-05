#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Focused SBDF2/RKF45 work-precision extension; no new spatial runs by default."""
import argparse
import gzip
import json
import shutil
import subprocess
import sys
from pathlib import Path
import numpy as np
import math
import re
from benchmark_work_precision import HERE, characterize, write_report
from compare_accuracy_references import compare
from compare_spatial_references import events
from convergence_metrics import activation_change_percent


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--mode',choices=('scout','cpu','gpu','spatial'),default='cpu')
    parser.add_argument('--ranks',type=int,default=24)
    args=parser.parse_args()
    if args.output.exists():parser.error('fresh output required')
    args.output.mkdir(parents=True)
    if args.mode=='spatial':
        selected_spatial(args)
        return
    if args.mode=='scout':
        configs=[('sbdf2',method,2e-6,1,1e-8,1e-6) for method in ('euler','RKF45')]
    elif args.mode=='gpu':
        configs=[('sbdf2',method,dt,10,1e-8,1e-6) for dt in (2e-6,1e-5,2e-5) for method in ('euler','rushLarsen')]
    else:
        configs=[(scheme,'RKF45',dt,1,1e-8,1e-6) for dt in (5e-7,1e-6,2e-6,1e-5,2e-5) for scheme in ('godunov','sbdf2')]
        configs += [('sbdf2',method,dt,10,1e-8,1e-6) for dt in (2e-6,1e-5,2e-5) for method in ('euler','rushLarsen')]
        configs += [('sbdf2','RKF45',2e-6,1,1e-10,1e-8)]
    backend='cuda' if args.mode=='gpu' else 'host'
    (args.output/'manifest.json').write_text(json.dumps({'ranks':args.ranks,'configs':configs,'physical_gpus':int(backend=='cuda'),'mode':args.mode},indent=2)+'\n')
    records=[]
    completed={}
    for i,(scheme,method,dt,n,absolute,relative) in enumerate(configs):
        case=args.output/f'{i:02d}-{scheme}-{method}-dt{dt:g}-n{n}'
        records.append({'case':str(case),'status':'running'});write_report(args.output,records)
        command=[sys.executable,str(HERE/'run_accuracy_reference.py'),'--output',str(case),'--backend',backend,'--interpolated-probes',
            '--study-kind','work_precision','--coupling',scheme,'--ranks',str(args.ranks),'--integrator',method,
            '--model','TWorld' if method=='RKF45' else 'TWorldcompactBatched','--dt',str(dt),'--substeps',str(n),
            '--abs-tol',str(absolute),'--rel-tol',str(relative)]
        if args.mode=='scout':command+=['--end','2e-5','--snapshot-interval','2e-5']
        with (args.output/f'runner-{i:02d}.log').open('w') as log:
            result=subprocess.run(command,stdout=log,stderr=subprocess.STDOUT)
        if result.returncode:
            records[-1].update(status='failed',returncode=result.returncode,reason=(args.output/f'runner-{i:02d}.log').read_text()[-2500:])
        elif args.mode=='scout':records[-1].update(status='scout_completed_sbdf2_refresh_and_exports_verified')
        else:
            try:
                records[-1]=characterize(case)
                completed[(scheme,method,dt,n,absolute,relative)]=case
            except Exception as error:records[-1].update(status='analysis_failed',reason=str(error))
        write_report(args.output,records)
        log=case/'log.cardiacFoam'
        if log.exists():
            with log.open('rb') as src,gzip.open(case/'log.cardiacFoam.gz','wb') as dst:shutil.copyfileobj(src,dst)
            log.unlink()
        print('SBDF2_CASE',case.name,records[-1].get('status','completed'),flush=True)
    if args.mode=='scout':
        if any(r['status']!='scout_completed_sbdf2_refresh_and_exports_verified' for r in records):raise RuntimeError('SBDF2 scout failed')
        return
    checks=[]
    for scheme in ('godunov','sbdf2'):
        for coarse,fine in [(2e-6,1e-6),(1e-6,5e-7)]:
            a=completed.get((scheme,'RKF45',coarse,1,1e-8,1e-6));b=completed.get((scheme,'RKF45',fine,1,1e-8,1e-6))
            if a and b:
                probes=[np.loadtxt(next((c/'postProcessing/spatialVmProbes').rglob('Vm')),comments='#',ndmin=2) for c in (a,b)]
                coarse_events,fine_events=map(events,probes)
                checks.append({'kind':'outer_dt_halving','scheme':scheme,'comparison':compare(a,b),
                    'interpolated_activation_changes_percent':activation_change_percent(coarse_events,fine_events),
                    'interpolated_activation_changes_seconds':[abs(x-y) if x is not None and y is not None else None for x,y in zip(coarse_events,fine_events)]})
    a=completed.get(('sbdf2','RKF45',2e-6,1,1e-8,1e-6));b=completed.get(('sbdf2','RKF45',2e-6,1,1e-10,1e-8))
    if a and b:checks.append({'kind':'ode_tolerance_refinement','comparison':compare(a,b)})
    orders={}
    for scheme in ('godunov','sbdf2'):
        rows=[c for c in checks if c.get('scheme')==scheme]
        if len(rows)==2:
            changes=[max(s['Vm']['max_abs'] for s in c['comparison']['snapshots']) for c in rows]
            orders[scheme]=math.log2(changes[0]/changes[1]) if min(changes)>0 else None
    (args.output/'coupling-convergence.json').write_text(json.dumps({'checks':checks,'observed_vm_change_order':orders,'note':'Measure empirical convergence; no nominal second-order assertion for the combined scheme.'},indent=2)+'\n')


def selected_spatial(args):
    """Spatial refinement followed by finest-grid timestep halving."""
    medium=args.output.parent/'cpu'/'05-sbdf2-RKF45-dt2e-06-n1'
    if not (medium/'result.json').exists():raise RuntimeError('medium SBDF2/RKF45 export required')
    cases=[]
    for label,shape,dt in [('h0',(175,75,1),2e-6),('h2',(700,300,1),2e-6),('h2-halfdt',(700,300,1),1e-6)]:
        case=args.output/label
        command=[sys.executable,str(HERE/'run_accuracy_reference.py'),'--output',str(case),
            '--study-kind','work_precision','--interpolated-probes','--model','TWorld','--integrator','RKF45',
            '--coupling','sbdf2','--ranks',str(args.ranks),'--dt',str(dt),'--mesh-shape',*map(str,shape),
            '--abs-tol','1e-8','--rel-tol','1e-6']
        with (args.output/f'{label}-runner.log').open('w') as log:subprocess.run(command,stdout=log,stderr=subprocess.STDOUT,check=True)
        cases.append(case)
    cases.insert(1,medium)
    baseline=json.loads((medium/'metadata.json').read_text())
    rows=[]
    for case in cases:
        metadata=json.loads((case/'metadata.json').read_text())
        for key in ('model','coupling','diffusion_ddt','library_sha256','end','abs_tol','rel_tol'):
            if metadata[key]!=baseline[key]:raise ValueError('spatial configuration mismatch: '+key)
        if metadata['dt']!=(1e-6 if case.name=='h2-halfdt' else baseline['dt']):raise ValueError('unexpected spatial/temporal step')
        for name in ('constant/electroProperties','system/fvSchemes','system/fvSolution'):
            if (case/name).read_bytes()!=(medium/name).read_bytes():raise ValueError('spatial inputs differ: '+name)
        def geometry(c,m):
            shape='('+' '.join(map(str,m['mesh_shape']))+')'
            return (c/'system/blockMeshDict').read_text().replace(shape,'(RESOLUTION)',1)
        if geometry(case,metadata)!=geometry(medium,baseline):raise ValueError('spatial geometry differs')
        path=next((case/'postProcessing/spatialVmProbes').rglob('Vm'))
        positions=re.findall(r'^# Probe \d+ (\([^\n]+\))',path.read_text(),re.M)
        if rows and positions!=rows[0]['positions']:raise ValueError('spatial probe positions differ')
        rows.append({'case':str(case),'cells':metadata['cells'],'dt_seconds':metadata['dt'],'positions':positions,
            'activation_seconds':events(np.loadtxt(path,comments='#',ndmin=2))})
    changes=[[abs(x-y) if x is not None and y is not None else None for x,y in zip(a['activation_seconds'],b['activation_seconds'])] for a,b in zip(rows,rows[1:])]
    percent=[activation_change_percent(a['activation_seconds'],b['activation_seconds']) for a,b in zip(rows,rows[1:])]
    accepted=[x is not None and y is not None and x<=2 and y<=2 for x,y in zip(percent[1],percent[2])]
    data={'cases':rows,'successive_activation_changes_seconds':changes,'successive_activation_changes_percent':percent,
        'acceptance_percent':2,'mesh_then_timestep_pass_per_probe':accepted,
        'note':'Same source-box cell-centre discretization as Euler pilot. Twenty-microsecond interpolated probe sampling. No pure propagation-order claim.'}
    (args.output/'sbdf2-spatial.json').write_text(json.dumps(data,indent=2)+'\n')
    lines=['# SBDF2/RKF45 spatial cross-check','', 'Spatial refinement at outer dt 2 µs, then finest-grid dt 1 µs; 10 ms.', '', '| Cells | Outer dt (µs) | Activation times at fixed probes (ms) |','|---:|---:|---|']
    for row in rows:lines.append(f"| {row['cells']} | {row['dt_seconds']*1e6:g} | "+', '.join(f'{x*1000:.6g}' if x is not None else 'unavailable' for x in row['activation_seconds'])+' |')
    lines+=['','Changes (µs):']+[', '.join(f'{x*1e6:.6g}' if x is not None else 'unavailable' for x in row) for row in changes]
    lines+=['','Changes (%; finer latency as denominator):']+[', '.join(f'{x:.6g}' if x is not None else 'unavailable' for x in row) for row in percent]
    (args.output/'SBDF2_SPATIAL_RESULTS.md').write_text('\n'.join(lines)+'\n')


if __name__=='__main__':main()
