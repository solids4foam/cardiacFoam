#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Focused CPU/CUDA checks before inheriting fixed-step accuracy across backends."""
import argparse
import json
from pathlib import Path
import numpy as np
from benchmark_propagation import run_case, compress
from compare_accuracy_references import compare


def strict_parity(host,cuda, *, allow_library_difference=False):
    characterization=compare(host,cuda,allow_backend_difference=True,
                             allow_library_difference=allow_library_difference)
    rh=json.loads((host/'result.json').read_text());rg=json.loads((cuda/'result.json').read_text())
    checks=[]
    for a,b in zip(rh['snapshots'],rg['snapshots']):
        if abs(a['time_seconds']-b['time_seconds'])>1e-12:raise ValueError('different saved times')
        with np.load(host/a['export']) as x,np.load(cuda/b['export']) as y:
            fields={}
            for field,atol,rtol in [('Vm',1e-10,1e-8),('ionicCurrent',1e-8,1e-7),('activationTime',1e-10,0)]:
                error=np.abs(x[field]-y[field]);fields[field]={'max_abs':float(error.max()),'atol':atol,'rtol':rtol,'passed':bool((error<=atol+rtol*np.abs(x[field])).all())}
            if 'states' in x.files:
                error=np.abs(x['states']-y['states']);atol=np.full(error.shape[1],1e-12);atol[0]=1e-7
                fields['states']={'max_abs_per_state':error.max(axis=0).tolist(),'passed':bool((error<=atol+1e-10*np.abs(x['states'])).all()),'voltage_atol_mV':1e-7,'other_atol':1e-12,'rtol':1e-10}
            checks.append({'time_seconds':a['time_seconds'],'fields':fields})
    return {'passed':all(v['passed'] for row in checks for v in row['fields'].values()),'checks':checks,'characterization':characterization}


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True);p.add_argument('--ranks',type=int,default=24)
    p.add_argument('--resume',action='store_true',help='reuse already validated completed case exports')
    a=p.parse_args()
    if a.output.exists() and not a.resume:p.error('fresh output required unless explicitly resuming')
    a.output.mkdir(parents=True,exist_ok=a.resume)
    configs=[('godunov','rushLarsen',5e-7,1)]+[(scheme,method,2e-5,10) for scheme in ('godunov','sbdf2') for method in ('euler','rushLarsen')]
    rows=[]
    for i,(scheme,method,dt,n) in enumerate(configs):
        cases={}
        for backend in ('host','cuda'):
            case=a.output/f'{i:02d}-{scheme}-{method}-{backend}'
            if a.resume and (case/'result.json').exists():
                metadata=json.loads((case/'metadata.json').read_text())
                for key,value in {'coupling':scheme,'integrator':method,'backend':backend,'dt':dt,'substeps':n,'ranks':a.ranks,'end':.004}.items():
                    if metadata[key]!=value:raise ValueError('resume configuration mismatch: '+key)
            else:
                with (a.output/f'runner-{i:02d}-{backend}.log').open('w') as log:
                    code=run_case(case,a.ranks,backend,method,scheme,dt,n,end_seconds=.004,log=log)
                if code:raise RuntimeError(f'parity setup/run failed: {case}')
            cases[backend]=case
        check=strict_parity(cases['host'],cases['cuda'])
        timings={k:json.loads((v/'result.json').read_text())['wall_seconds'] for k,v in cases.items()}
        timing_sources={k:json.loads((v/'result.json').read_text()).get('wall_seconds_source','outer subprocess wall timer') for k,v in cases.items()}
        rows.append({'scheme':scheme,'method':method,'dt':dt,'substeps':n,'timings':timings,'timing_sources':timing_sources,**check})
        data={'ranks':a.ranks,'physical_gpus':1,'end_seconds':.004,'rows':rows,'all_passed':len(rows)==len(configs) and all(r['passed'] for r in rows),
            'scope':'Upstroke/stimulus-switching CPU/GPU parity, not a repeated kernel-performance campaign.'}
        if data['all_passed']:
            reference=rows[0]['timings'];data['selected_reference_backend']='cuda' if reference['cuda']<=reference['host'] else 'host'
            data['selection_scope']='Single upstroke prefix at equal24rank allocation; useful reference scheduling choice, not a universal speedup claim.'
        (a.output/'backend-parity.json').write_text(json.dumps(data,indent=2)+'\n')
        for case in cases.values():compress(case)
        print('PROPAGATION_BACKEND_PARITY',scheme,method,check['passed'],timings,flush=True)
        if not check['passed']:raise RuntimeError('CPU/GPU parity failed; do not inherit accuracy')


if __name__=='__main__':main()
