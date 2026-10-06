#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Characterize reference refinement; no accuracy budget is silently certified."""
import argparse
import gzip
import fcntl
import json
import re
from pathlib import Path
import shutil
import numpy as np


def compare(a,b, *, compare_probes=True, allow_backend_difference=False, allow_time_scheme_difference=False, allow_common_probe_times=False, allow_library_difference=False):
    """Compare full fields; disable probes only for explicitly separate sampling grids."""
    ma=json.loads((a/'metadata.json').read_text());mb=json.loads((b/'metadata.json').read_text())
    aliases={'TWorldcompactBatched':'TWorld','TWorld':'TWorld'}
    if aliases.get(ma['model'],ma['model'])!=aliases.get(mb['model'],mb['model']):
        raise ValueError('different equation models')
    for case in (a,b):
        if not (case/'constant/electroProperties').is_file():raise ValueError('missing physical-input evidence')
    def physical_properties(case):
        text=(case/'constant/electroProperties').read_text()
        text=re.sub(r'(?m)^\s*(?:ionicModel|batchedIntegrator|batchedSubsteps|batchedParallelCells|batchedRushLarsenFusion|batchedCudaDetailedProfiling|solver|absTol|relTol|maxSteps)\s+[^;]*;', '', text)
        if allow_time_scheme_difference:
            text=re.sub(r'(?m)^\s*timeCouplingScheme\s+(?:godunov|sbdf2)\s*;', '', text)
        return re.sub(r'\s+',' ',text).strip()
    if physical_properties(a)!=physical_properties(b):raise ValueError('physical properties differ')
    for name in ('system/fvSchemes','system/fvSolution','system/blockMeshDict'):
        x=(a/name).read_text();y=(b/name).read_text()
        if name=='system/fvSchemes' and allow_time_scheme_difference:
            x=re.sub(r'(?m)^(\s*default\s+)(?:Euler|backward)\s*;',r'\1TIME_SCHEME;',x)
            y=re.sub(r'(?m)^(\s*default\s+)(?:Euler|backward)\s*;',r'\1TIME_SCHEME;',y)
        if x!=y:raise ValueError('spatial/PDE inputs differ: '+name)
    if ma['backend']!=mb['backend'] and not (allow_backend_difference and {ma['backend'],mb['backend']}=={'host','cuda'}):
        raise ValueError('reference backend mismatch')
    for key in ('mesh','end','coupling','diffusion_ddt','diffusion_algorithm','library_sha256'):
        if key == 'library_sha256' and allow_library_difference:
            continue
        if allow_time_scheme_difference and key in ('coupling','diffusion_ddt'):
            if (ma['coupling'],ma['diffusion_ddt']) not in (('godunov','Euler'),('sbdf2','backward')) or (mb['coupling'],mb['diffusion_ddt']) not in (('godunov','Euler'),('sbdf2','backward')):
                raise ValueError('unsupported time scheme comparison')
            continue
        if ma[key]!=mb[key]:raise ValueError('reference configuration mismatch: '+key)
    ra=json.loads((a/'result.json').read_text());rb=json.loads((b/'result.json').read_text())
    if not ra['completed'] or not rb['completed']:raise ValueError('incomplete reference')
    rows=[]
    for snapshot in ra['snapshots']:
        other=next(s for s in rb['snapshots'] if abs(s['time_seconds']-snapshot['time_seconds'])<1e-12)
        row={'time_seconds':snapshot['time_seconds']}
        with np.load(a/snapshot['export']) as x,np.load(b/other['export']) as y:
            for field in ('Vm','ionicCurrent'):
                delta=x[field]-y[field]
                if not np.isfinite(delta).all():raise ValueError('nonfinite comparison')
                scale=1000 if field=='Vm' else 1
                row[field]={'max_abs':float(np.max(np.abs(delta))*scale),'rms':float(np.sqrt(np.mean(delta*delta))*scale),'unit':'mV' if field=='Vm' else 'stored_field_units'}
            aa=x['activationTime'];bb=y['activationTime'];both=(aa>=0)&(bb>=0)
            row['activationTime']={'activated_cells_a':int((aa>=0).sum()),'activated_cells_b':int((bb>=0).sum()),'activation_mask_mismatch_cells':int(((aa>=0)!=(bb>=0)).sum()),'max_abs_seconds':float(np.max(np.abs(aa[both]-bb[both]))) if both.any() else None}
            if 'states' in x.files:
                delta=x['states']-y['states'];row['states']={'max_abs_per_state':np.max(np.abs(delta),axis=0).tolist(),'rms_per_state':np.sqrt(np.mean(delta*delta,axis=0)).tolist(),'note':'Per-state model units; voltage at index 0 is mV for TWorld. No unscaled aggregate acceptance criterion.'}
        rows.append(row)
    probes=[]
    for field in (('Vm','ionicCurrent','activationTime') if compare_probes else ()):
        pa=list((a/'postProcessing/referenceProbes').rglob(field));pb=list((b/'postProcessing/referenceProbes').rglob(field))
        if len(pa)!=1 or len(pb)!=1:raise ValueError('expected one fresh probe segment')
        positions_a=re.findall(r'^# Probe \d+ (\([^\n]+\))',pa[0].read_text(),re.M)
        positions_b=re.findall(r'^# Probe \d+ (\([^\n]+\))',pb[0].read_text(),re.M)
        if positions_a!=positions_b:raise ValueError('physical probe positions differ')
        x=np.loadtxt(pa[0],comments='#',ndmin=2);y=np.loadtxt(pb[0],comments='#',ndmin=2)
        if allow_common_probe_times:
            common,ix,iy=np.intersect1d(np.round(x[:,0],12),np.round(y[:,0],12),return_indices=True)
            if len(common)<2:raise ValueError('insufficient common probe times')
            x=x[ix];y=y[iy]
        if x.shape!=y.shape or not np.allclose(x[:,0],y[:,0],atol=1e-12,rtol=0):raise ValueError('probe time grid mismatch')
        delta=x[:,1:]-y[:,1:];scale=1000 if field=='Vm' else 1
        if not np.isfinite(delta).all():raise ValueError('nonfinite probe comparison')
        if field=='activationTime':
            both=(x[:,1:]>=0)&(y[:,1:]>=0)
            probes.append({'field':field,'activation_mask_mismatch_per_probe':np.sum((x[:,1:]>=0)!=(y[:,1:]>=0),axis=0).tolist(),
                'compared_activated_samples_per_probe':both.sum(axis=0).tolist(),
                'max_abs_seconds_per_probe':[float(np.max(np.abs(delta[both[:,i],i]))) if both[:,i].any() else None for i in range(delta.shape[1])],
                'samples':len(x)})
        else:
            probes.append({'field':field,'max_abs_per_probe':(np.max(np.abs(delta),axis=0)*scale).tolist(),'rms_per_probe':(np.sqrt(np.mean(delta*delta,axis=0))*scale).tolist(),'unit':'mV' if field=='Vm' else 'stored_field_units','samples':len(x)})
    return {'a':str(a),'b':str(b),'dt_a':ma['dt'],'dt_b':mb['dt'],'integrator_a':ma['integrator'],'integrator_b':mb['integrator'],
        'coupling_a':ma['coupling'],'coupling_b':mb['coupling'],'diffusion_ddt_a':ma['diffusion_ddt'],'diffusion_ddt_b':mb['diffusion_ddt'],
        'backend_a':ma['backend'],'backend_b':mb['backend'],'snapshots':rows,'probes':probes}


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('root',type=Path);p.add_argument('--compress-logs',action='store_true');p.add_argument('--include-rkf45',action='store_true');p.add_argument('--include-finer',action='store_true');args=p.parse_args()
    checks=[]
    for mesh in ('large','small'):
        for a,b in [('euler-0p5us','euler-0p25us'),('euler-0p25us','euler-0p125us'),('euler-0p125us','rl-0p125us')]:
            checks.append(compare(args.root/f'{mesh}-{a}',args.root/f'{mesh}-{b}'))
    if args.include_rkf45:
        for mesh in ('large','small'):
            for a,b in [('euler-0p125us','rkf45-0p125us-tight'),('rkf45-0p125us-tight','rkf45-0p125us-tighter'),('rl-0p125us','rkf45-0p125us-tighter')]:
                checks.append(compare(args.root/f'{mesh}-{a}',args.root/f'{mesh}-{b}'))
    if args.include_finer:
        for mesh in ('large','small'):
            for a,b in [('euler-0p125us','euler-0p0625us'),('euler-0p0625us','euler-0p03125us')]:
                checks.append(compare(args.root/f'{mesh}-{a}',args.root/f'{mesh}-{b}'))
    filename='temporal-finer-reference-comparisons.json' if args.include_finer else ('rkf45-reference-comparisons.json' if args.include_rkf45 else 'reference-refinement.json')
    (args.root/filename).write_text(json.dumps({'status':'characterized_pending_declared_accuracy_budget_and_longer_decomposition_checks','comparisons':checks},indent=2)+'\n')
    if args.compress_logs:
        with (args.root/'.log-compression.lock').open('a') as lock:
            fcntl.flock(lock,fcntl.LOCK_EX)
            for path in args.root.glob('*/log.cardiacFoam'):
                result=path.parent/'result.json'
                if not result.exists() or not json.loads(result.read_text()).get('completed'):continue
                target=path.with_suffix(path.suffix+'.gz')
                if target.exists():raise FileExistsError(target)
                with path.open('rb') as src,gzip.open(target,'wb') as dst:shutil.copyfileobj(src,dst)
                path.unlink()
    from update_accuracy_ledger import update
    update(args.root)
    print('REFERENCE_REFINEMENT_EXPORTED',len(checks),flush=True)

if __name__=='__main__':main()
