#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Measure fixed-mesh accuracy, cost and finite-completion status against a refined reference."""
import argparse
import datetime
import gzip
import json
import os
from pathlib import Path
import subprocess
import shutil
import sys
import numpy as np
from compare_accuracy_references import compare

HERE = Path(__file__).resolve().parent
REFERENCE_ROOT = Path('/home/simao/cardiacFoam-runs/electrophysiology-gpu-accuracy-reference-20261005')
REFERENCE = REFERENCE_ROOT/'large-euler-0p03125us'


def characterize(case, reference=REFERENCE, *, allow_common_probe_times=False):
    metadata=json.loads((case/'metadata.json').read_text())
    result=json.loads((case/'result.json').read_text())
    comparison=compare(reference,case,allow_backend_difference=True,allow_time_scheme_difference=True,allow_common_probe_times=allow_common_probe_times)
    final=comparison['snapshots'][-1]
    reference_result=json.loads((reference/'result.json').read_text())
    with np.load(reference/reference_result['snapshots'][-1]['export']) as x,np.load(case/result['snapshots'][-1]['export']) as y:
        reference_activation=x['activationTime'];candidate_activation=y['activationTime']
        common=(reference_activation>0)&(candidate_activation>=0)
        activation_percent=float(np.max(100*np.abs(candidate_activation[common]-reference_activation[common])/reference_activation[common])) if common.any() else None
    reference_excursion_mV=1000*(max(s['fields']['Vm']['max'] for s in reference_result['snapshots'])-min(s['fields']['Vm']['min'] for s in reference_result['snapshots']))
    phases=[]
    for snapshot in result['snapshots']:
        row={'physical_time_seconds':snapshot['time_seconds']}
        for label,key in [('ionic','cardiac::ionic.advance'),('diffusion','cardiac::diffusion.implicit')]:
            row[label+'_max_rank_seconds']=max(p.get(key,{}).get('totalTime',0) for p in snapshot['profiles'])
        row['ionic_refresh_max_rank_seconds']=max(p.get('cardiac::ionic.refresh',{}).get('totalTime',0) for p in snapshot['profiles'])
        row['ionic_max_rank_seconds']=max(p.get('cardiac::ionic.advance',{}).get('totalTime',0)+p.get('cardiac::ionic.refresh',{}).get('totalTime',0) for p in snapshot['profiles'])
        phases.append(row)
    return {'case':str(case),'backend':metadata['backend'],'model':metadata['model'],
        'ranks':metadata['ranks'],'physical_gpus':int(metadata['backend']=='cuda'),
        'coupling':metadata['coupling'],'diffusion_ddt':metadata['diffusion_ddt'],
        'dt_seconds':metadata['dt'],'integrator':metadata['integrator'],
        'substeps':metadata['substeps'],'ode_dt_seconds':metadata['ode_dt_seconds'],
        'abs_tol':metadata.get('abs_tol'),'rel_tol':metadata.get('rel_tol'),
        'wall_seconds':result['wall_seconds'],
        'max_saved_field_vm_mV':max(s['Vm']['max_abs'] for s in comparison['snapshots']),
        'final_activation_max_change_ms':None if final['activationTime']['max_abs_seconds'] is None else final['activationTime']['max_abs_seconds']*1000,
        'final_activation_max_change_percent':activation_percent,
        'activation_percent_definition':'Maximum relative change among cells activated in both runs, divided by reference latency from stimulus start (0 s). Masks remain separate.',
        'vm_normalized_rms_percent':100*max(s['Vm']['rms'] for s in comparison['snapshots'])/reference_excursion_mV if reference_excursion_mV>0 else None,
        'vm_normalization':'Global reference Vm excursion over saved fields; avoids division by zero at Vm crossing.',
        'final_activation_mask_mismatches':final['activationTime']['activation_mask_mismatch_cells'],
        'final_activated_cells':final['activationTime']['activated_cells_b'],
        'finite_saved_outputs_and_completed':True,'phases':phases,
        'comparison':comparison}


def write_report(root, records, *, reference=REFERENCE, end_seconds=.01):
    reference_metadata=json.loads((reference/'metadata.json').read_text())
    original_reference=reference==REFERENCE
    data={'updated_at_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),
        'mesh_shape':[350,150,1],'cells':52500,'domain_mm':[20,3,1],
        'reference':str(reference),'reference_outer_ionic_dt_us':reference_metadata['dt']*1e6,
        'reference_last_halving_vm_mV':0.243232 if original_reference else None,'reference_last_halving_activation_us':0.633929 if original_reference else None,
        'end_seconds':end_seconds,'records':records,
        'scope':'Single-run work/precision screening on one fixed mesh. Completion/finite saved outputs describe only the stated horizon. No full-AP or unconditional stability claim.'}
    (root/'work-precision.json').write_text(json.dumps(data,indent=2)+'\n')
    lines=['# Fixed-mesh accuracy versus runtime and stability', '',
        f'350×150×1 = 52,500 cells; 20×3×1 mm slab; TWorld (93 states); {end_seconds*1000:g} ms.',
        'Schemes are labeled per row: Godunov/Euler or SBDF2/backward, implicit diffusion. CUDA rows use one physical GPU.',
        f"Reference: CPU {reference_metadata['integrator']} outer dt {reference_metadata['dt']*1e6:g} µs. Errors are differences from this finite-step reference.",
        'Reference convergence and missing events are tracked separately in the convergence reports.',
        'The user accepts this activation scale for progressing with the study. No additional spatial refinement gate.',
        'Walltimes are single screening runs, with shared-node load; paired repeats follow for shortlisted configurations.', '',
        '| Case | Backend | MPI | Coupling/ddt | Method | deltaT (µs) | Substeps | ODE dt (µs) | absTol/relTol | Wall (s) | Max Vm difference (mV) | Max activation difference (ms) | Activation mask mismatches | Status |',
        '|---|---|---:|---|---|---:|---:|---:|---|---:|---:|---:|---:|---|']
    for r in records:
        if 'wall_seconds' not in r:
            lines.append(f"| {Path(r['case']).name} | — | — | — | — | — | — | — | — | — | — | — | — | {r['status']} |")
            continue
        ode='adaptive' if r['ode_dt_seconds'] is None else f"{r['ode_dt_seconds']*1e6:g}"
        tol='—' if r['abs_tol'] is None else f"{r['abs_tol']:g}/{r['rel_tol']:g}"
        activation='unavailable' if r['final_activation_max_change_ms'] is None else f"{r['final_activation_max_change_ms']:.6g}"
        lines.append(f"| {Path(r['case']).name} | {r['backend']} | {r['ranks']} | {r['coupling']}/{r['diffusion_ddt']} | {r['integrator']} | {r['dt_seconds']*1e6:g} | {r['substeps']} | {ode} | {tol} | {r['wall_seconds']:.3f} | {r['max_saved_field_vm_mV']:.6g} | {activation} | {r['final_activation_mask_mismatches']} | completed, finite saved outputs |")
    lines+=['', 'Activation errors compare cells activated in both runs; mask mismatches are separate. Missing propagation is not zero error.',
        'Maximum-rank ionic/diffusion cumulative profiles versus physical time, per-state differences and full field comparisons are retained in JSON.',
        'A numerical failure, launch error and backend mismatch are recorded as failures with the exact reason; they are not all classified as instability.',
        'Figures: accuracy-vs-runtime.png and cost-vs-physical-time.png.']
    (root/'WORK_PRECISION_RESULTS.md').write_text('\n'.join(lines)+'\n')
    good=[r for r in records if 'wall_seconds' in r]
    if not good:return
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig,axes=plt.subplots(1,2,figsize=(12,5))
    for r in good:
        label=f"{r['backend']}/{r['coupling']}/{r['integrator']}/np{r['ranks']}/dt{r['dt_seconds']*1e6:g}/n{r['substeps']}"
        for ax,key in zip(axes,['final_activation_max_change_ms','max_saved_field_vm_mV']):
            if r[key] is not None:ax.scatter(r['wall_seconds'],r[key],s=25,label=label)
    for ax,ylabel in zip(axes,['Maximum activation difference (ms)','Maximum saved-field Vm difference (mV)']):
        ax.set_xlabel('Solver walltime (s)');ax.set_ylabel(ylabel);ax.set_xscale('log');ax.grid(alpha=.3)
    if len(good)<=12:axes[1].legend(fontsize=6)
    fig.suptitle(f'Fixed 52,500-cell mesh; {end_seconds*1000:g} ms; differences from numerical reference')
    fig.tight_layout();fig.savefig(root/'accuracy-vs-runtime.png',dpi=170);plt.close(fig)
    fig,axes=plt.subplots(1,2,figsize=(12,5))
    for r in good:
        for ax,key in zip(axes,['ionic_max_rank_seconds','diffusion_max_rank_seconds']):
            ax.plot([p['physical_time_seconds']*1000 for p in r['phases']],[p[key] for p in r['phases']],alpha=.65)
    for ax,label in zip(axes,['Ionic','Diffusion']):
        ax.set_xlabel('Physical time (ms)');ax.set_ylabel(label+' cumulative max-rank time (s)');ax.grid(alpha=.3)
    fig.tight_layout();fig.savefig(root/'cost-vs-physical-time.png',dpi=170);plt.close(fig)
    percent_rows=[r for r in good if r.get('final_activation_max_change_percent') is not None]
    if percent_rows:
        fig,ax=plt.subplots(figsize=(7,4.5))
        for r in percent_rows:ax.scatter(r['wall_seconds'],r['final_activation_max_change_percent'],s=25)
        ax.axhline(2,color='black',linestyle='--',label='2% activation change')
        ax.set_xlabel('Solver walltime (s)');ax.set_ylabel('Maximum activation difference (%)')
        ax.set_xscale('log');ax.grid(alpha=.3);ax.legend()
        fig.suptitle('Common activated cells; missing activation tracked separately')
        fig.tight_layout();fig.savefig(root/'activation-percent-vs-runtime.png',dpi=170);plt.close(fig)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--phase',choices=('scout','screen','serial','gpu-serial','reference-summary'),default='screen')
    p.add_argument('--ranks',type=int,default=48)
    a=p.parse_args()
    if a.output.exists():p.error('fresh output required')
    a.output.mkdir(parents=True)
    records=[]
    if a.phase=='reference-summary':
        for suffix in ['euler-0p5us','euler-0p25us','euler-0p125us','euler-0p0625us','rl-0p125us','rkf45-0p125us-tighter']:
            records.append(characterize(REFERENCE_ROOT/('large-'+suffix)))
        write_report(a.output,records);return
    if a.phase=='scout':
        configs=[('cuda','euler',2e-6,1)]
    elif a.phase=='serial':
        configs=[('host',method,5e-7,1) for method in ('euler','rushLarsen')]
    elif a.phase=='gpu-serial':
        configs=[('cuda',method,5e-7,1) for method in ('euler','rushLarsen')]
        configs += [('cuda',method,dt,n) for dt in (2e-6,1e-5,2e-5)
            for method in ('euler','rushLarsen') for n in (1,5,10)]
    else:
        configs=[(backend,method,dt,n) for dt in (5e-7,2e-6,1e-5,2e-5)
            for method in ('euler','rushLarsen') for n in (1,5,10) for backend in ('host','cuda')]
        configs += [('host','RKF45',dt,1) for dt in (5e-7,2e-6,1e-5,2e-5)]
    manifest={'phase':a.phase,'job':os.environ.get('SLURM_JOB_ID'),'ranks':a.ranks,
        'configurations':configs,'reference':str(REFERENCE),'physical_gpus':1 if a.phase!='serial' else 0}
    (a.output/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    for i,(backend,method,dt,n) in enumerate(configs):
        case=a.output/f'{i:02d}-{backend}-{method}-dt{dt:g}-n{n}-np{a.ranks}'
        records.append({'case':str(case),'status':'running'});write_report(a.output,records)
        command=[sys.executable,str(HERE/'run_accuracy_reference.py'),'--output',str(case),
            '--study-kind','work_precision','--backend',backend,'--ranks',str(a.ranks),
            '--integrator',method,'--model','TWorld' if method=='RKF45' else 'TWorldcompactBatched',
            '--dt',str(dt),'--substeps',str(n),'--abs-tol','1e-8','--rel-tol','1e-6']
        if a.phase=='scout':command+=['--end','2e-5','--snapshot-interval','2e-5']
        with (a.output/f'runner-{i:02d}.log').open('w') as log:
            completed=subprocess.run(command,stdout=log,stderr=subprocess.STDOUT)
        if completed.returncode:
            records[-1].update(status='failed',returncode=completed.returncode,reason=(a.output/f'runner-{i:02d}.log').read_text()[-2500:])
        elif a.phase=='scout':
            records[-1].update(status='scout_completed_backend_and_exports_verified')
        else:
            try:records[-1]=characterize(case)
            except Exception as error:records[-1].update(status='analysis_failed',reason=str(error))
        write_report(a.output,records)
        solver_log=case/'log.cardiacFoam'
        if solver_log.exists():
            with solver_log.open('rb') as src,gzip.open(case/'log.cardiacFoam.gz','wb') as dst:
                shutil.copyfileobj(src,dst)
            solver_log.unlink()
        print('WORK_PRECISION_CASE',case.name,records[-1].get('status','completed'),flush=True)
    if a.phase=='scout' and any(r['status']!='scout_completed_backend_and_exports_verified' for r in records):
        raise RuntimeError('CUDA scout failed')


if __name__=='__main__':main()
