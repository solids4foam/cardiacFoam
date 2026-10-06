#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Run a pinned CPU/CUDA accuracy case, exporting compact evidence."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import socket
import subprocess
import numpy as np
import benchmark_gpu as bench
import benchmark_single_gpu_mpi as mpi
import slurm_cpu_binding as binding


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, required=True)
    model_tissues = dict(bench.MODEL_TISSUES, TWorld='epicardialCells')
    p.add_argument('--model', choices=model_tissues, default='TWorldcompactBatched')
    p.add_argument('--mesh', choices=bench.MESHES, default='large')
    p.add_argument('--mesh-shape', nargs=3, type=int, help='controlled spatial refinement within the same physical domain')
    p.add_argument('--study-kind', choices=('temporal','spatial','work_precision'), default='temporal')
    p.add_argument('--backend', choices=('host','cuda'), default='host')
    p.add_argument('--coupling', choices=('godunov','sbdf2'), default='godunov')
    p.add_argument('--interpolated-probes', action='store_true')
    p.add_argument('--probe-x-mm', nargs='+', type=float, help='ordered physical x positions; y=1.25 mm, z=0.5 mm')
    p.add_argument('--ranks', type=int, default=48)
    p.add_argument('--dt', type=float, default=5e-7)
    p.add_argument('--end', type=float, default=.01)
    p.add_argument('--integrator', choices=('euler','rushLarsen','RKF45'), default='euler')
    p.add_argument('--substeps', type=int, default=1)
    p.add_argument('--rush-larsen-fusion', choices=('on', 'off'), default='off')
    p.add_argument('--cuda-detailed-profiling', action='store_true')
    p.add_argument('--nsys', action='store_true', help='trace a separate CUDA run; walltime includes profiler overhead')
    p.add_argument('--abs-tol', type=float, default=1e-10)
    p.add_argument('--rel-tol', type=float, default=1e-8)
    p.add_argument('--snapshot-interval', type=float, default=.002)
    p.add_argument('--probe-interval', type=float, default=2e-5)
    p.add_argument('--keep-fields', action='store_true')
    p.add_argument('--export-existing', action='store_true', help='validate/export a completed solver run without rerunning it')
    p.add_argument('--backend-evidence-log', type=Path)
    a = p.parse_args()
    if a.export_existing:
        recover_export(a.output, a.backend_evidence_log)
        return
    if a.probe_x_mm is not None and (not all(np.isfinite(x) and 0<x<20 for x in a.probe_x_mm) or sorted(set(a.probe_x_mm))!=a.probe_x_mm):
        p.error('probe positions must be unique, ordered and inside the 20 mm domain')
    adaptive = a.integrator == 'RKF45'
    if a.nsys and a.backend != 'cuda':
        p.error('Nsight CUDA tracing requires the CUDA backend')
    if adaptive != (a.model == 'TWorld'):
        p.error('RKF45 requires scalar --model TWorld; fixed methods require a batched model')
    if adaptive and a.backend != 'host':
        p.error('scalar RKF45 is a CPU implementation')
    if not np.isfinite(a.abs_tol) or not np.isfinite(a.rel_tol) or min(a.abs_tol,a.rel_tol)<=0:
        p.error('positive finite adaptive tolerances required')
    if a.output.exists() or a.ranks < 1 or a.substeps < 1 or min(a.dt,a.end,a.snapshot_interval,a.probe_interval)<=0:
        p.error('fresh output and positive settings required')
    for time in (a.end,a.snapshot_interval,a.probe_interval,.002):
        if abs(time/a.dt-round(time/a.dt)) > 1e-6:
            p.error('end, output and stimulus transition must align with dt')
    if a.ranks>int(os.environ.get('SLURM_NTASKS','1')):
        p.error('insufficient allocated MPI slots')
    shape=tuple(a.mesh_shape or bench.MESHES[a.mesh])
    if min(shape)<1 or shape[2]!=1:p.error('positive 2D mesh shape with nz=1 required')
    a.output = a.output.resolve()
    allocation = binding.allocation()
    os.sched_setaffinity(0,set(allocation['os_cpu_ids']))
    env = dict(os.environ, OMP_NUM_THREADS='1',
        CUDA_VISIBLE_DEVICES='-1' if a.backend=='host' else os.environ.get('CUDA_VISIBLE_DEVICES','0'))
    config = argparse.Namespace(dt=a.dt,substeps=a.substeps,integrator=a.integrator,
        ionic_model=a.model,tissue=model_tissues[a.model],time_coupling_scheme=a.coupling,bueno_euler_fusion='off')
    case = bench.case_inputs(a.output,a.mesh,a.end,config,profile=True)
    if a.mesh_shape:
        block=case/'system/blockMeshDict';old='('+' '.join(map(str,bench.MESHES[a.mesh]))+')';new='('+' '.join(map(str,shape))+')'
        if block.read_text().count(old)!=1:raise ValueError('cannot identify mesh cell count')
        block.write_text(block.read_text().replace(old,new,1))
    cpufile = case/'cpu-allocation.json'
    cpufile.write_text(json.dumps(allocation,indent=2)+'\n')
    props = case/'constant/electroProperties'
    bench.set_entry(props,'stimulusLocationMax','(0.001500001 0.001500001 0.001)')
    if adaptive:
        text=re.sub(r'(?m)^\s*batched(?:Integrator|Substeps)\s+[^;]+;\n?', '', props.read_text())
        text=text.replace('    solver RKF45;',f'    solver RKF45;\n    absTol {a.abs_tol:.17g};\n    relTol {a.rel_tol:.17g};')
        if 'absTol' not in text or 'relTol' not in text:raise ValueError('adaptive solver configuration failed')
        props.write_text(text)
    else:
        props.write_text(props.read_text().replace('    tissue    ', '    batchedParallelCells false;\n    tissue    ',1))
        if a.model == 'TWorldcompactBatched':
            props.write_text(props.read_text().replace('    batchedParallelCells false;',
                '    batchedParallelCells false;\n'
                f'    batchedRushLarsenFusion {"true" if a.rush_larsen_fusion == "on" else "false"};\n'
                f'    batchedCudaDetailedProfiling {str(a.cuda_detailed_profiling).lower()};', 1))
    control=case/'system/controlDict'
    for key,value in [('writeInterval',a.snapshot_interval),('timePrecision',12),('writePrecision',17)]:
        bench.set_entry(control,key,value)
    probe_x=[0.00065,0.00125,0.00305,0.01005,0.01805] if a.probe_x_mm is None else [x/1000 for x in a.probe_x_mm]
    locations='\n'.join(f'            ({x:.17g} 0.00125 0.0005)' for x in probe_x)
    with control.open('a') as f:
        f.write('''\nfunctions
{
    referenceProbes
    {
        type probes;
        libs ("libsampling.so");
        writeControl runTime;
        writeInterval PROBE_INTERVAL;
        fields (Vm ionicCurrent activationTime);
        probeLocations
        (
PROBE_LOCATIONS
        );
    }
}
'''.replace('PROBE_INTERVAL',format(a.probe_interval,'.17g')).replace('PROBE_LOCATIONS',locations))
    if a.study_kind=='spatial' or a.interpolated_probes:
        # Keep nearest-cell diagnostic probes; use interpolated voltage for mesh-independent events.
        text=control.read_text();needle='        fields (Vm ionicCurrent activationTime);'
        block=text[text.index('    referenceProbes'):text.rindex('}')] # One function block.
        extra=block.replace('referenceProbes','spatialVmProbes',1).replace(needle,'        fields (Vm);\n        interpolationScheme cellPoint;',1)
        text=text[:text.rindex('}')]+extra+text[text.rindex('}'):];control.write_text(text)
    schemes=case/'system/fvSchemes'
    diffusion_ddt='backward' if a.coupling=='sbdf2' else 'Euler'
    text,n=re.subn(r'(?m)^(\s*default\s+)backward\s*;',lambda m:m[1]+diffusion_ddt+';',schemes.read_text());assert n==1
    schemes.write_text(text)
    (case/'system/decomposeParDict').write_text('FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }\n'+f'numberOfSubdomains {a.ranks};\nmethod simple;\nsimpleCoeffs {{ n ({a.ranks} 1 1); delta 0.001; }}\n')
    lib=Path(env['FOAM_USER_LIBBIN'])/'libionicModels.so'
    frozen_commit=env.get('CARDIAC_STUDY_SOURCE_COMMIT')
    metadata={**vars(a),'output':str(case),'allocation':allocation,'source_commit':frozen_commit or subprocess.check_output(['git','rev-parse','HEAD'],cwd=bench.REPO,text=True).strip(),
        'source_dirty':False if frozen_commit else bool(subprocess.check_output(['git','status','--porcelain'],cwd=bench.REPO,text=True).strip()),
        'frozen_source':bool(frozen_commit),
        'library':str(lib),'library_sha256':hashlib.sha256(lib.read_bytes()).hexdigest(),
        'mesh_shape':list(shape),'cells':int(np.prod(shape)),
        'backend':a.backend,'mps_pipe_directory':env.get('CUDA_MPS_PIPE_DIRECTORY') if a.backend=='cuda' else None,
        'coupling':a.coupling,'diffusion_ddt':diffusion_ddt,'diffusion_algorithm':'implicit',
        'ode_dt_seconds':None if adaptive else a.dt/a.substeps,
        'substeps':None if adaptive else a.substeps,'ode_step_control':'adaptive' if adaptive else 'fixed',
        'abs_tol':a.abs_tol if adaptive else None,'rel_tol':a.rel_tol if adaptive else None,'reference_status':'candidate_pending_temporal_and_decomposition_checks',
        'initial_loadavg':os.getloadavg(),'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        'input_sha256':{str(path.relative_to(case)):hashlib.sha256(path.read_bytes()).hexdigest() for directory in ('constant','system') for path in (case/directory).rglob('*') if path.is_file()}}
    (case/'metadata.json').write_text(json.dumps(metadata,indent=2)+'\n')
    from update_accuracy_ledger import update
    if a.study_kind=='temporal':update(case.parent)
    elif a.study_kind=='spatial':
        from compare_spatial_references import update as spatial_update
        spatial_update(case.parent)
    bench.command(['blockMesh'],case,env,'log.blockMesh')
    if a.ranks>1: bench.command(['decomposePar'],case,env,'log.decomposePar')
    command=['python3',str(Path(binding.__file__).resolve()),'bind','--allocation',str(cpufile),'--records',str(case/'cpu-binding'),'--','cardiacFoam']
    if a.ranks>1:
        host=os.environ.get('SLURMD_NODENAME',socket.gethostname())
        command=['mpirun','--host',f'{host}:{a.ranks}','--bind-to','none','--map-by','slot','-np',str(a.ranks)]+command+['-parallel']
    print('REFERENCE_STARTED',a.model,a.mesh,a.integrator,a.dt,a.ranks,flush=True)
    if a.nsys:
        # Trace the whole process tree so all MPS clients are represented.
        # This installed Nsight version uses the legacy software CUDA trace
        # for --trace=cuda; hardware tracing is not used with MPS.
        command=['nsys','profile','--trace=cuda,nvtx','--sample=none',
                 '--cpuctxsw=none','--force-overwrite=false','--output=trace']+command
    wall=bench.command(command,case,env,'log.cardiacFoam')
    if a.nsys:
        bench.command(['nsys','export','--type=sqlite','--output=trace.sqlite',
                       'trace.nsys-rep'],case,env,'log.nsys-export')
    (case/'solver-timing.json').write_text(json.dumps({'wall_seconds':wall,'source':'outer subprocess wall timer'})+'\n')
    export_case(a,allocation,wall,metadata)


def export_case(a,allocation,wall,metadata,evidence_log=None):
    case=a.output
    shape=metadata['mesh_shape']
    from update_accuracy_ledger import update
    bench.verify(case,a.backend)
    backend_evidence=cuda_rank_evidence(case,a.ranks,evidence_log) if a.backend=='cuda' else {'kind':'host_dispatch'}
    records=[json.loads((case/'cpu-binding'/f'rank-{r}.json').read_text()) for r in range(a.ranks)]
    assert all(r['after']==[allocation['os_cpu_ids'][r['rank']]] for r in records)
    cells=int(np.prod(shape));processors=[case] if a.ranks==1 else [case/f'processor{r}' for r in range(a.ranks)]
    maps=[np.arange(cells)] if a.ranks==1 else [mpi.scalar_list(proc/'constant/polyMesh/cellProcAddressing') for proc in processors]
    assert np.array_equal(np.sort(np.concatenate(maps)),np.arange(cells))
    times=sorted([d.name for d in processors[0].iterdir() if d.is_dir() and re.fullmatch(r'[0-9.eE+-]+',d.name) and float(d.name)>0],key=float)
    if not times or abs(float(times[-1])-a.end)>a.dt/4: raise RuntimeError('final time mismatch')
    if a.coupling=='sbdf2':
        for proc in processors:
            profile=bench.read_phase_profile(proc/times[-1]/'uniform/profiling')
            expected=round(a.end/a.dt)
            if profile.get('cardiac::ionic.refresh',{}).get('calls')!=expected:
                raise RuntimeError('SBDF2 ionic refresh count does not match the step count')
    summaries=[]
    for time in times:
        values={field:np.empty(cells) for field in ('Vm','ionicCurrent','activationTime')}
        profiles=[]
        for proc,mapping in zip(processors,maps):
            for field,array in values.items():array[mapping]=bench.scalar_field(proc/time/field,len(mapping))
            profiles.append(bench.read_phase_profile(proc/time/'uniform/profiling'))
        summary={'time_seconds':float(time),'fields':{field:{'min':float(array.min()),'max':float(array.max())} for field,array in values.items()},'profiles':profiles}
        if time==times[-1]:
            local=[mpi.states(proc/time/(a.model+'State')) for proc in processors]
            allstates=np.empty((cells,local[0].shape[1]))
            for array,mapping in zip(local,maps):allstates[mapping]=array
            if not np.isfinite(allstates).all():raise RuntimeError('nonfinite assembled states')
            values['states']=allstates
        filename=f'snapshot-{time}.npz';np.savez_compressed(case/filename,**values)
        summary['export']=filename;summary['sha256']=hashlib.sha256((case/filename).read_bytes()).hexdigest();summaries.append(summary)
    probes=list((case/'postProcessing/referenceProbes').rglob('Vm'))
    if not probes: raise RuntimeError('probe output missing')
    for path in (case/'postProcessing/referenceProbes').rglob('*'):
        if path.is_file():
            data=np.loadtxt(path,comments='#',ndmin=2)
            if not np.isfinite(data).all():raise RuntimeError('nonfinite probe output')
    if a.study_kind=='spatial' or a.interpolated_probes:
        paths=list((case/'postProcessing/spatialVmProbes').rglob('Vm'))
        if len(paths)!=1 or not np.isfinite(np.loadtxt(paths[0],comments='#',ndmin=2)).all():
            raise RuntimeError('missing or nonfinite interpolated Vm probes')
    result={'completed':True,'wall_seconds':wall,'cpu_bindings_verified':True,'backend_evidence':backend_evidence,'snapshots':summaries,'reference_status':metadata['reference_status']}
    timing=case/'solver-timing.json'
    if timing.exists():result['wall_seconds_source']=json.loads(timing.read_text())['source']
    (case/'result.json').write_text(json.dumps(result,indent=2)+'\n')
    if not a.keep_fields:
        from benchmark_execution_pipeline import prune_generated
        removed=prune_generated(case)
        (case/'cleanup.json').write_text(json.dumps({'bytes_removed':removed,'after_compact_export':True})+'\n')
    if a.study_kind=='temporal':update(case.parent)
    elif a.study_kind=='spatial':
        from compare_spatial_references import update as spatial_update
        spatial_update(case.parent)
    print('REFERENCE_COMPLETE',a.model,a.mesh,a.integrator,a.dt,wall,flush=True)


def cuda_rank_evidence(case,ranks,evidence_log=None):
    # OpenFOAM Info is master-only; other-rank CUDA announcements are suppressed.
    records=[json.loads((case/'cpu-binding'/f'rank-{r}.json').read_text()) for r in range(ranks)]
    if ranks==1:return {'kind':'master CUDA announcement and completed run','rank_pids':{'0':records[0]['pid']}}
    path=Path(evidence_log) if evidence_log else Path(os.environ['CUDA_MPS_LOG_DIRECTORY'])/'monitor.log'
    expected={r['pid'] for r in records};groups=[];current=set()
    evidence=path.read_bytes()
    for line in evidence.decode().splitlines():
        if line.strip().isdigit():current.add(int(line.strip()))
        else:
            if current:groups.append(current)
            current=set()
    if current:groups.append(current)
    if not any(expected<=group for group in groups):raise RuntimeError('MPI solver PIDs not all observed together as MPS GPU clients')
    (case/'backend-client-evidence.log').write_bytes(evidence)
    return {'kind':'MPS client PID matched to every rank binding record','monitor':str(path),
        'monitor_snapshot':'backend-client-evidence.log','monitor_sha256':hashlib.sha256(evidence).hexdigest(),'rank_pids':{str(r['rank']):r['pid'] for r in records},'concurrent_ranks_verified':ranks}


def recover_export(case,evidence_log):
    case=case.resolve()
    if (case/'result.json').exists():raise FileExistsError('completed export already exists')
    metadata=json.loads((case/'metadata.json').read_text())
    for name,digest in metadata['input_sha256'].items():
        if hashlib.sha256((case/name).read_bytes()).hexdigest()!=digest:raise ValueError('input changed: '+name)
    if hashlib.sha256(Path(metadata['library']).read_bytes()).hexdigest()!=metadata['library_sha256']:raise ValueError('library changed')
    timing=case/'solver-timing.json'
    if not timing.exists():
        values=re.findall(r'ClockTime = ([0-9.eE+-]+) s', (case/'log.cardiacFoam').read_text())
        if not values:raise ValueError('missing recovery timing')
        timing.write_text(json.dumps({'wall_seconds':float(values[-1]),'source':'rounded solver ClockTime; original subprocess timer lost on verification error'})+'\n')
    a=argparse.Namespace(**metadata);a.output=case
    export_case(a,metadata['allocation'],json.loads(timing.read_text())['wall_seconds'],metadata,evidence_log)
    (case/'export-recovery.json').write_text(json.dumps({'recovered_without_solver_rerun':True,'exporter_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'original_source_commit':metadata['source_commit']},indent=2)+'\n')

if __name__=='__main__':main()
