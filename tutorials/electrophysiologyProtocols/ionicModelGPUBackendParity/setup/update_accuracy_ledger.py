#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Refresh an evidence-root ledger of fixed-mesh temporal convergence candidates."""
import argparse
import csv
import datetime
import fcntl
import io
import json
import math
import os
from pathlib import Path
from compare_accuracy_references import compare


def atomic(path,text):
    temporary=path.with_name(path.name+f'.tmp-{os.getpid()}')
    temporary.write_text(text);temporary.replace(path)


def update(root):
    root=Path(root)
    with (root/'.study-ledger.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        cases=[]
        for mesh in ('large','small'):
            for label in ('euler-0p5us','euler-0p25us','euler-0p125us','euler-0p0625us','euler-0p03125us','rl-0p125us','rkf45-0p125us-tight','rkf45-0p125us-tighter'):
                directory=root/f'{mesh}-{label}'
                row={'case':directory.name,'mesh':mesh,'cells':52500 if mesh=='large' else 1500,'status':'not_started','model':None,'integrator':None,'outer_dt_seconds':None,'substeps':None,'ode_dt_seconds':None,'abs_tol':None,'rel_tol':None,'job_id':None,'wall_seconds':None}
                try:
                    if (directory/'metadata.json').exists():
                        m=json.loads((directory/'metadata.json').read_text());row.update(status='started_pending_completed_export',model=m['model'],integrator=m['integrator'],outer_dt_seconds=m['dt'],substeps=m['substeps'],ode_dt_seconds=m['ode_dt_seconds'],abs_tol=m.get('abs_tol'),rel_tol=m.get('rel_tol'),job_id=m['allocation']['job_id'])
                    if (directory/'result.json').exists():
                        r=json.loads((directory/'result.json').read_text())
                        if r.get('completed'):row.update(status='completed',wall_seconds=r['wall_seconds'])
                except json.JSONDecodeError:
                    row['status']='metadata_or_result_write_in_progress'
                cases.append(row)
        comparisons=[];convergence=[]
        for mesh in ('large','small'):
            mesh_rows=[]
            for left,right,kind in [('euler-0p5us','euler-0p25us','outer_dt_refinement'),('euler-0p25us','euler-0p125us','outer_dt_refinement'),('euler-0p125us','euler-0p0625us','outer_dt_refinement'),('euler-0p0625us','euler-0p03125us','outer_dt_refinement'),('euler-0p125us','rl-0p125us','ionic_method_crosscheck'),('euler-0p125us','rkf45-0p125us-tight','ionic_method_crosscheck'),('rkf45-0p125us-tight','rkf45-0p125us-tighter','ode_tolerance_refinement'),('rl-0p125us','rkf45-0p125us-tighter','ionic_method_crosscheck')]:
                a=root/f'{mesh}-{left}';b=root/f'{mesh}-{right}'
                if not all(next(r['status'] for r in cases if r['case']==p.name)=='completed' for p in (a,b)):continue
                result=compare(a,b);result.update(mesh=mesh,kind=kind);comparisons.append(result)
                activation=result['snapshots'][-1]['activationTime']
                row={'mesh':mesh,'kind':kind,'coarser_case':a.name,'finer_case':b.name,'dt_a_seconds':result['dt_a'],'dt_b_seconds':result['dt_b'],'saved_field_vm_change_max_mV':max(r['Vm']['max_abs'] for r in result['snapshots']),'saved_field_vm_change_rms_max_mV':max(r['Vm']['rms'] for r in result['snapshots']),'probe_vm_change_max_mV':max(next(r for r in result['probes'] if r['field']=='Vm')['max_abs_per_probe']),'final_activation_change_max_seconds':activation['max_abs_seconds'],'final_activation_mask_mismatches':activation['activation_mask_mismatch_cells'],'observed_order_from_field_changes':None,'reference_accepted':False}
                if kind=='outer_dt_refinement':mesh_rows.append(row)
                convergence.append(row)
            for first,second in zip(mesh_rows,mesh_rows[1:]):
                e1=first['saved_field_vm_change_max_mV'];e2=second['saved_field_vm_change_max_mV']
                if e1>0 and e2>0:second['observed_order_from_field_changes']=math.log2(e1/e2)
        data={'updated_at_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'status':'reference_candidates_pending_convergence_threshold_and_validation','acceptance_thresholds':None,'cases':cases,'convergence':convergence,'comparisons':comparisons}
        atomic(root/'study-results.json',json.dumps(data,indent=2)+'\n')
        for name,rows in [('study-runs.csv',cases),('study-convergence.csv',convergence)]:
            out=io.StringIO()
            if rows:
                writer=csv.DictWriter(out,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
            atomic(root/name,out.getvalue())
        text=f"# Live temporal-convergence results\n\nUpdated {data['updated_at_utc']}. Each mesh has its own temporal limit.\nNo reference is accepted yet; thresholds and validation remain pending.\nStarted cases may still be running, exporting or failed; check Slurm/logs.\n\n| Case | State | Job | deltaT (µs) | Method | Substeps | absTol / relTol |\n|---|---|---|---:|---|---:|---|\n"
        for row in cases:
            dt=f"{row['outer_dt_seconds']*1e6:g}" if row['outer_dt_seconds'] else '—'
            tol=f"{row['abs_tol']} / {row['rel_tol']}" if row['abs_tol'] is not None else '—'
            text+=f"| {row['case']} | {row['status']} | {row['job_id'] or '—'} | {dt} | {row['integrator'] or '—'} | {row['substeps'] if row['substeps'] is not None else '—'} | {tol} |\n"
        text+='\n| Mesh | Comparison | Type | Max field Vm change (mV) | Max probe Vm change (mV) | Final activation change (µs) | Mask mismatches | Observed order |\n|---|---|---|---:|---:|---:|---:|---:|\n'
        for row in convergence:
            act=f"{row['final_activation_change_max_seconds']*1e6:.6g}" if row['final_activation_change_max_seconds'] is not None else 'unavailable'
            order=f"{row['observed_order_from_field_changes']:.4g}" if row['observed_order_from_field_changes'] is not None else 'pending'
            text+=f"| {row['mesh']} | {row['coarser_case']} → {row['finer_case']} | {row['kind']} | {row['saved_field_vm_change_max_mV']:.6g} | {row['probe_vm_change_max_mV']:.6g} | {act} | {row['final_activation_mask_mismatches']} | {order} |\n"
        text+='\nChanges between numerical solutions are not exact-solution errors. Observed order is descriptive, not certification. Missing activation is recorded separately. RKF45 tolerance refinement at fixed outer dt does not establish outer-dt convergence. Timing entries are diagnostic single runs, not matched-accuracy performance winners.\n\nData: study-results.json, study-runs.csv, study-convergence.csv. Figures: temporal-convergence.png, activation-convergence.png. Source/input hashes and detailed profiles remain in each case.\n'
        atomic(root/'STUDY_RESULTS.md',text)
        # Measured points only: no extrapolation from the initial pair.
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        fig,axes=plt.subplots(1,2,figsize=(11,4))
        for mesh in ('large','small'):
            points=[r for r in convergence if r['mesh']==mesh and r['kind']=='outer_dt_refinement']
            if points:axes[0].plot([r['dt_b_seconds']*1e6 for r in points],[r['saved_field_vm_change_max_mV'] for r in points],'o',label=f'{mesh}: saved fields')
            for r in comparisons:
                if r['mesh']==mesh and r['kind']=='outer_dt_refinement':axes[1].plot([x['time_seconds']*1000 for x in r['snapshots']],[x['Vm']['max_abs'] for x in r['snapshots']],marker='o',label=f"{mesh}: {r['dt_a']*1e6:g}→{r['dt_b']*1e6:g} µs")
        axes[0].set(xlabel='Finer outer deltaT (µs)',ylabel='Maximum saved-field change (mV)',title='Fixed-mesh temporal refinement')
        axes[1].set(xlabel='Physical time (ms)',ylabel='Maximum field change (mV)',title='Change over physical time')
        for ax in axes:
            ax.grid(alpha=.25)
            if ax.lines:ax.legend(fontsize=8)
        fig.tight_layout();tmp=root/f'temporal-convergence.tmp-{os.getpid()}.png';fig.savefig(tmp,dpi=160);plt.close(fig);tmp.replace(root/'temporal-convergence.png')
        fig,axes=plt.subplots(1,2,figsize=(11,4))
        for mesh in ('large','small'):
            points=[r for r in convergence if r['mesh']==mesh and r['kind']=='outer_dt_refinement' and r['final_activation_change_max_seconds'] is not None]
            if points:axes[0].plot([r['dt_b_seconds']*1e6 for r in points],[r['final_activation_change_max_seconds']*1e6 for r in points],'o',label=mesh)
            for r in comparisons:
                if r['mesh']==mesh and r['kind']=='outer_dt_refinement':
                    rows=[x for x in r['snapshots'] if x['activationTime']['max_abs_seconds'] is not None]
                    axes[1].plot([x['time_seconds']*1000 for x in rows],[x['activationTime']['max_abs_seconds']*1e6 for x in rows],marker='o',label=f"{mesh}: {r['dt_a']*1e6:g}→{r['dt_b']*1e6:g} µs")
        axes[0].set(xlabel='Finer outer deltaT (µs)',ylabel='Final activation-time change (µs)',title='Temporal refinement of activation time')
        axes[1].set(xlabel='Physical time (ms)',ylabel='Maximum activation-time change (µs)',title='Cells activated in both solutions')
        for ax in axes:
            ax.grid(alpha=.25)
            if ax.lines:ax.legend(fontsize=8)
        fig.tight_layout();tmp=root/f'activation-convergence.tmp-{os.getpid()}.png';fig.savefig(tmp,dpi=160);plt.close(fig);tmp.replace(root/'activation-convergence.png')
        return data

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('root',type=Path);args=p.parse_args();d=update(args.root);print('LEDGER_UPDATED',len(d['cases']),len(d['comparisons']))
