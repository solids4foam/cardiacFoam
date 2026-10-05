#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Track mesh-refinement activation events at fixed physical, interpolated probes."""
import argparse
import datetime
import json
import math
from pathlib import Path
import re
import numpy as np


def events(values):
    result=[]
    for column in values[:,1:].T:
        crossings=np.flatnonzero((column[:-1]<0)&(column[1:]>=0))
        if len(crossings):
            i=int(crossings[0]);fraction=-column[i]/(column[i+1]-column[i])
            result.append(float(values[i,0]+fraction*(values[i+1,0]-values[i,0])))
        else:result.append(None)
    return result


def update(root):
    root=Path(root);cases=[];metadata=[]
    for label,shape in [('h0',(175,75,1)),('h1',(350,150,1)),('h2',(700,300,1))]:
        case=root/f'{label}-euler-0p125us';row={'case':case.name,'mesh_shape':shape,'cells':math.prod(shape),'status':'not_started'}
        if (case/'metadata.json').exists():
            m=json.loads((case/'metadata.json').read_text());row.update(status='started_pending_completed_export',dt_seconds=m['dt'],ranks=m['ranks'],job_id=m['allocation']['job_id'])
        if (case/'result.json').exists():
            result=json.loads((case/'result.json').read_text())
            if result.get('completed'):
                row.update(status='completed',wall_seconds=result['wall_seconds'])
                paths=list((case/'postProcessing/spatialVmProbes').rglob('Vm'))
                if len(paths)!=1:raise ValueError('one spatial probe segment required')
                text=paths[0].read_text();positions=re.findall(r'^# Probe \d+ (\([^\n]+\))',text,re.M)
                values=np.loadtxt(paths[0],comments='#',ndmin=2)
                if not np.isfinite(values).all():raise ValueError('nonfinite spatial probe values')
                row['positions']=positions;row['activation_seconds']=events(values)
                row['sampling_sensitivity_seconds']={}
                for stride in (2,4):
                    coarser=events(values[::stride]);row['sampling_sensitivity_seconds'][str(stride)]=[abs(x-y) if x is not None and y is not None else None for x,y in zip(row['activation_seconds'],coarser)]
                metadata.append((m,case));
        cases.append(row)
    # Validate unchanged physics/geometry while allowing the declared cell counts.
    if len(metadata)>1:
        m0,c0=metadata[0]
        for m,c in metadata[1:]:
            for key in ('model','dt','end','integrator','substeps','library_sha256','coupling','diffusion_ddt','diffusion_algorithm'):
                if m[key]!=m0[key]:raise ValueError('spatial configuration mismatch: '+key)
            for name in ('constant/electroProperties','system/fvSchemes','system/fvSolution'):
                if (c/name).read_bytes()!=(c0/name).read_bytes():raise ValueError('spatial physical inputs differ: '+name)
            def geometry(case,meta):
                text=(case/'system/blockMeshDict').read_text();shape='('+' '.join(map(str,meta['mesh_shape']))+')'
                if text.count(shape)!=1:raise ValueError('unexpected mesh shape input')
                return text.replace(shape,'(RESOLUTION)',1)
            if geometry(c,m)!=geometry(c0,m0):raise ValueError('domain or grading changed')
    comparisons=[]
    for a,b in zip(cases,cases[1:]):
        if a['status']!='completed' or b['status']!='completed':continue
        if a['positions']!=b['positions']:raise ValueError('physical probes changed')
        changes=[abs(x-y) if x is not None and y is not None else None for x,y in zip(a['activation_seconds'],b['activation_seconds'])]
        comparisons.append({'coarse':a['case'],'fine':b['case'],'activation_changes_seconds':changes,'missing_event_indices':[i for i,x in enumerate(changes) if x is None],'reference_accepted':False})
    data={'updated_at_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'status':'spatial_pilot_temporal_error_and_acceptance_threshold_pending','observable':'first zero-volt crossing of cellPoint-interpolated Vm at fixed physical probes; linear interpolation between 5 microsecond samples','cases':cases,'comparisons':comparisons,'observed_order_per_probe':None}
    if len(comparisons)==2:
        data['observed_order_per_probe']=[math.log2(x/y) if x is not None and y is not None and x>0 and y>0 else None for x,y in zip(comparisons[0]['activation_changes_seconds'],comparisons[1]['activation_changes_seconds'])]
    (root/'spatial-results.json').write_text(json.dumps(data,indent=2)+'\n')
    text=f"# Spatial activation-time convergence\n\nUpdated {data['updated_at_utc']}. Diagnostic pilot; no convergence floor is certified.\nEach grid uses outer/ionic dt 0.125 µs, CPU Euler/Godunov and implicit Euler diffusion.\nTemporal-error checks and chosen acceptance thresholds remain required.\n\n| Case | Cells | Status | Activation times at probes (ms; unavailable if no crossing) |\n|---|---:|---|---|\n"
    for row in cases:
        values=', '.join(f'{x*1000:.6g}' if x is not None else 'unavailable' for x in row.get('activation_seconds',[])) or 'pending'
        text+=f"| {row['case']} | {row['cells']} | {row['status']} | {values} |\n"
    text+='\n| Mesh refinement | Activation changes per probe (µs) |\n|---|---|\n'
    for row in comparisons:
        values=', '.join(f'{x*1e6:.6g}' if x is not None else 'unavailable' for x in row['activation_changes_seconds']);text+=f"| {row['coarse']} → {row['fine']} | {values} |\n"
    text+='\nCompare the 5 µs event estimates with 10/20 µs resampling to quantify sampling sensitivity separately. Temporal refinement on each relevant grid is required before attributing a plateau to spatial discretization. Missing far-probe activation limits the 10 ms pilot; it does not represent zero error. JSON retains positions, events, sampling sensitivity and descriptive observed order.\n'
    text+='\nThe existing cell-centre stimulus selection can change the effective forced region between grids. Review stimulus-discretization.json when available before fitting a spatial order. Figure: spatial-activation-convergence.png.\n'
    (root/'SPATIAL_RESULTS.md').write_text(text)
    complete=[row for row in cases if row['status']=='completed']
    if complete:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        fig,axes=plt.subplots(1,2,figsize=(11,4.2))
        for i in range(len(complete[0]['activation_seconds'])):
            points=[(20/row['mesh_shape'][0],row['activation_seconds'][i]*1000) for row in complete if row['activation_seconds'][i] is not None]
            if points:
                axes[0].plot(*zip(*points),marker='o',label=f'Probe {i+1}')
            changes=[(20/next(row for row in cases if row['case']==c['fine'])['mesh_shape'][0],c['activation_changes_seconds'][i]*1e6) for c in comparisons if c['activation_changes_seconds'][i] is not None]
            if changes:
                axes[1].plot(*zip(*changes),marker='o',label=f'Probe {i+1}')
        axes[0].set_ylabel('Activation time (ms)')
        axes[1].set_ylabel('Successive mesh change (µs)')
        for ax in axes:
            ax.set_xlabel('Cell width in x (mm)');ax.grid(alpha=.3)
            if ax.lines:ax.legend()
        fig.suptitle('Spatial pilot: fixed dt 0.125 µs; no floor certified')
        fig.tight_layout();fig.savefig(root/'spatial-activation-convergence.png',dpi=170);plt.close(fig)
    return data

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('root',type=Path);args=p.parse_args();d=update(args.root);print('SPATIAL_LEDGER_UPDATED',len(d['comparisons']))
