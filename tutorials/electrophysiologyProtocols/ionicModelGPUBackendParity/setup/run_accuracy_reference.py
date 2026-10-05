#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Run a pinned parallel CPU temporal-reference candidate, exporting compact evidence."""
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
    p.add_argument('--model', choices=bench.MODEL_TISSUES, default='TWorldcompactBatched')
    p.add_argument('--mesh', choices=bench.MESHES, default='large')
    p.add_argument('--ranks', type=int, default=48)
    p.add_argument('--dt', type=float, default=5e-7)
    p.add_argument('--end', type=float, default=.01)
    p.add_argument('--integrator', choices=('euler','rushLarsen'), default='euler')
    p.add_argument('--substeps', type=int, default=1)
    p.add_argument('--snapshot-interval', type=float, default=.002)
    p.add_argument('--probe-interval', type=float, default=2e-5)
    p.add_argument('--keep-fields', action='store_true')
    a = p.parse_args()
    if a.output.exists() or a.ranks < 1 or a.substeps < 1 or min(a.dt,a.end,a.snapshot_interval,a.probe_interval)<=0:
        p.error('fresh output and positive settings required')
    for time in (a.end,a.snapshot_interval,a.probe_interval,.002):
        if abs(time/a.dt-round(time/a.dt)) > 1e-6:
            p.error('end, output and stimulus transition must align with dt')
    if a.ranks>int(os.environ.get('SLURM_NTASKS','1')):
        p.error('insufficient allocated MPI slots')
    a.output = a.output.resolve()
    allocation = binding.allocation()
    os.sched_setaffinity(0,set(allocation['os_cpu_ids']))
    env = dict(os.environ, OMP_NUM_THREADS='1', CUDA_VISIBLE_DEVICES='-1')
    config = argparse.Namespace(dt=a.dt,substeps=a.substeps,integrator=a.integrator,
        ionic_model=a.model,tissue=bench.MODEL_TISSUES[a.model],time_coupling_scheme='godunov',bueno_euler_fusion='off')
    case = bench.case_inputs(a.output,a.mesh,a.end,config,profile=True)
    cpufile = case/'cpu-allocation.json'
    cpufile.write_text(json.dumps(allocation,indent=2)+'\n')
    props = case/'constant/electroProperties'
    bench.set_entry(props,'stimulusLocationMax','(0.001500001 0.001500001 0.001)')
    props.write_text(props.read_text().replace('    tissue    ', '    batchedParallelCells false;\n    tissue    ',1))
    control=case/'system/controlDict'
    for key,value in [('writeInterval',a.snapshot_interval),('timePrecision',12),('writePrecision',17)]:
        bench.set_entry(control,key,value)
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
            (0.00065 0.00125 0.0005)
            (0.00125 0.00125 0.0005)
            (0.00305 0.00125 0.0005)
            (0.01005 0.00125 0.0005)
            (0.01805 0.00125 0.0005)
        );
    }
}
'''.replace('PROBE_INTERVAL',format(a.probe_interval,'.17g')))
    schemes=case/'system/fvSchemes'
    text,n=re.subn(r'(?m)^(\s*default\s+)backward\s*;',r'\1Euler;',schemes.read_text());assert n==1
    schemes.write_text(text)
    (case/'system/decomposeParDict').write_text('FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }\n'+f'numberOfSubdomains {a.ranks};\nmethod simple;\nsimpleCoeffs {{ n ({a.ranks} 1 1); delta 0.001; }}\n')
    lib=Path(env['FOAM_USER_LIBBIN'])/'libionicModels.so'
    metadata={**vars(a),'output':str(case),'allocation':allocation,'source_commit':subprocess.check_output(['git','rev-parse','HEAD'],cwd=bench.REPO,text=True).strip(),
        'source_dirty':bool(subprocess.check_output(['git','status','--porcelain'],cwd=bench.REPO,text=True).strip()),
        'library':str(lib),'library_sha256':hashlib.sha256(lib.read_bytes()).hexdigest(),
        'backend':'host','coupling':'godunov','diffusion_ddt':'Euler','diffusion_algorithm':'implicit',
        'ode_dt_seconds':a.dt/a.substeps,'reference_status':'candidate_pending_temporal_and_decomposition_checks',
        'initial_loadavg':os.getloadavg(),'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        'input_sha256':{str(path.relative_to(case)):hashlib.sha256(path.read_bytes()).hexdigest() for directory in ('constant','system') for path in (case/directory).rglob('*') if path.is_file()}}
    (case/'metadata.json').write_text(json.dumps(metadata,indent=2)+'\n')
    bench.command(['blockMesh'],case,env,'log.blockMesh')
    if a.ranks>1: bench.command(['decomposePar'],case,env,'log.decomposePar')
    command=['python3',str(Path(binding.__file__).resolve()),'bind','--allocation',str(cpufile),'--records',str(case/'cpu-binding'),'--','cardiacFoam']
    if a.ranks>1:
        host=os.environ.get('SLURMD_NODENAME',socket.gethostname())
        command=['mpirun','--host',f'{host}:{a.ranks}','--bind-to','none','--map-by','slot','-np',str(a.ranks)]+command+['-parallel']
    print('REFERENCE_STARTED',a.model,a.mesh,a.integrator,a.dt,a.ranks,flush=True)
    wall=bench.command(command,case,env,'log.cardiacFoam')
    bench.verify(case,'host')
    records=[json.loads((case/'cpu-binding'/f'rank-{r}.json').read_text()) for r in range(a.ranks)]
    assert all(r['after']==[allocation['os_cpu_ids'][r['rank']]] for r in records)
    cells=int(np.prod(bench.MESHES[a.mesh]));processors=[case] if a.ranks==1 else [case/f'processor{r}' for r in range(a.ranks)]
    maps=[np.arange(cells)] if a.ranks==1 else [mpi.scalar_list(proc/'constant/polyMesh/cellProcAddressing') for proc in processors]
    assert np.array_equal(np.sort(np.concatenate(maps)),np.arange(cells))
    times=sorted([d.name for d in processors[0].iterdir() if d.is_dir() and re.fullmatch(r'[0-9.eE+-]+',d.name) and float(d.name)>0],key=float)
    if not times or abs(float(times[-1])-a.end)>a.dt/4: raise RuntimeError('final time mismatch')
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
    result={'completed':True,'wall_seconds':wall,'cpu_bindings_verified':True,'snapshots':summaries,'reference_status':metadata['reference_status']}
    (case/'result.json').write_text(json.dumps(result,indent=2)+'\n')
    if not a.keep_fields:
        from benchmark_execution_pipeline import prune_generated
        removed=prune_generated(case)
        (case/'cleanup.json').write_text(json.dumps({'bytes_removed':removed,'after_compact_export':True})+'\n')
    print('REFERENCE_COMPLETE',a.model,a.mesh,a.integrator,a.dt,wall,flush=True)

if __name__=='__main__':main()
