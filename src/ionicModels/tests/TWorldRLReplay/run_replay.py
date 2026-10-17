#!/usr/bin/env python3
"""Bounded synthetic RL smoke, fixture validator and fixed-work client runner."""
import argparse, hashlib, json, os, pathlib, subprocess, time
import numpy as np

def sha(p): return hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()
def fixture(binary, root, cells, updates):
    seed=root/'seed.bin'
    dims=list(map(int,subprocess.check_output([binary,'--seed',str(seed)],text=True).split()))
    ns,nc,vi,support,gna=dims; data=np.fromfile(seed,dtype='<f8')
    x=np.repeat(data[:ns,None],cells,axis=1)
    # Constructed spatial voltage mixture; all other states remain initialized rest.
    vv=np.array([-86.,-30.,20.,-5.])[np.arange(cells)%4]
    voltage=np.tile(vv,(updates,1))
    prefix=root/'fixture'
    arrays={'states':x,'constants':data[ns:],'voltage':voltage}
    for name,a in arrays.items(): a.astype('<f8').tofile(str(prefix)+'.'+name)
    ids=np.arange(cells,dtype='<i8');ids.tofile(str(prefix)+'.ids')
    meta={'version':2,'model':'TWorld','precision':'float64','cells':cells,'updates':updates,'states':ns,'constants':nc,'voltage_state':vi,'support':support,'mutation_constant':gna,'layout':'state-major','time_unit':'ms','voltage_unit':'mV','physical_start_s':0.,'outer_dt_s':25e-6,'substeps':4,'stimulus':{'start_ms':0.,'period_ms':1.,'nStim1':1,'duration_ms':.02,'amplitude':1.,'period_s2_ms':0.,'nStim2':0},'provenance':'CONSTRUCTED CONTROL: default rest states; imposed rest/upstroke/plateau voltage mixture. Not physiological trajectory.','seed_sha256':sha(seed),'binary_sha256':sha(binary),'files':{n:sha(str(prefix)+'.'+n) for n in [*arrays,'ids']}}
    write_contract(prefix,meta)
    pathlib.Path(str(prefix)+'.json').write_text(json.dumps(meta,indent=2))
    return prefix

def contract_text(m):
    stim=m['stimulus']
    fields=[2,m['states'],m['constants'],m['voltage_state'],m['support'],m['physical_start_s'],m['outer_dt_s'],m['substeps'],stim['start_ms'],stim['period_ms'],stim['duration_ms'],stim['amplitude'],stim['period_s2_ms'],stim['nStim1'],stim['nStim2']]
    return ' '.join(str(x) for x in fields)+'\n'
def write_contract(prefix,m):
    pathlib.Path(str(prefix)+'.contract').write_text(contract_text(m))
    m['contract_sha256']=sha(str(prefix)+'.contract')

def validate(prefix):
    m=json.loads(pathlib.Path(str(prefix)+'.json').read_text())
    if m['version']!=2 or m['model']!='TWorld' or m['precision']!='float64' or m['time_unit']!='ms' or m['voltage_unit']!='mV' or not np.isfinite(m['physical_start_s']) or m['physical_start_s']<0 or m['outer_dt_s']!=25e-6 or m['substeps']!=4 or m['layout']!='state-major' or m['states']!=93 or m['constants']!=274 or m['support']!=89 or m['voltage_state']!=0 or not isinstance(m['cells'],int) or not isinstance(m['updates'],int) or m['cells']<1 or m['updates']<1: raise ValueError('inconsistent replay metadata')
    stim=m['stimulus']
    if set(stim)!={'start_ms','period_ms','duration_ms','amplitude','period_s2_ms','nStim1','nStim2'} or not all(np.isfinite(x) for x in stim.values()) or stim['duration_ms']<0 or any(not isinstance(stim[k],int) or stim[k]<0 for k in ['nStim1','nStim2']):raise ValueError('invalid stimulus contract')
    if sha(str(prefix)+'.contract')!=m['contract_sha256'] or pathlib.Path(str(prefix)+'.contract').read_text()!=contract_text(m):raise ValueError('metadata/compiled contract mismatch')
    sizes={'states':m['cells']*m['states'],'constants':m['constants'],'voltage':m['cells']*m['updates'],'ids':m['cells']}
    if pathlib.Path(str(prefix)+'.cell_constants').exists(): sizes['cell_constants']=m['cells']*m['constants']
    for name,n in sizes.items():
        path=str(prefix)+'.'+name
        if pathlib.Path(path).stat().st_size!=n*8:raise ValueError('fixture byte dimension mismatch '+name)
        a=np.fromfile(path,dtype='<i8' if name=='ids' else '<f8')
        if len(a)!=n or not np.isfinite(a).all() or sha(path)!=m['files'][name]: raise ValueError('invalid fixture '+name)
    ids=np.fromfile(str(prefix)+'.ids',dtype='<i8')
    voltage=np.fromfile(str(prefix)+'.voltage',dtype='<f8')
    if np.any(voltage==0.): raise ValueError('0 mV hits existing GHK singularity; invalid smoke control')
    if len(np.unique(ids))!=len(ids): raise ValueError('duplicate cell IDs')
    return m

def run(binary,prefix,out,mode,cadence,repeats=1):
    m=validate(prefix)
    with open(str(out)+'.csv','w') as log: subprocess.run([binary,str(m['cells']),str(m['updates']),str(repeats),'1',str(out),mode,cadence,str(prefix)],stdout=log,check=True)

def main():
    p=argparse.ArgumentParser();p.add_argument('binary');p.add_argument('output');p.add_argument('--cells',type=int,default=257);p.add_argument('--updates',type=int,default=8);a=p.parse_args()
    root=pathlib.Path(a.output);root.mkdir(parents=True,exist_ok=False)
    prefix=fixture(a.binary,root,a.cells,a.updates);m=validate(prefix)
    reference=None;errors={}
    for cadence in ['resident','service','completion']:
        for mode in ['separate','fused','cpu']: run(a.binary,prefix,root/(cadence+'-'+mode+'.bin'),mode,cadence,3)
        x=np.fromfile(root/(cadence+'-separate.bin'),dtype='<f8');y=np.fromfile(root/(cadence+'-fused.bin'),dtype='<f8')
        if not np.isfinite(x).all() or not np.isfinite(y).all() or np.any(np.abs(x-y)>1e-12+1e-10*np.abs(x)): raise RuntimeError('state/rate/support/current parity failed')
        cpu=np.fromfile(root/(cadence+'-cpu.bin'),dtype='<f8')
        if cpu.shape!=x.shape or not np.isfinite(cpu).all() or np.any(np.abs(cpu-x)>1e-12+1e-10*np.abs(x)):raise RuntimeError('same-fixture CPU parity failed')
        errors[cadence+'-cpu-vs-gpu']=float(np.max(np.abs(cpu-x)))
        errors[cadence+'-separate-vs-fused']=float(np.max(np.abs(x-y)))
        if reference is None:reference=x
        elif np.any(np.abs(x-reference)>1e-12+1e-10*np.abs(reference)):raise RuntimeError('cross-cadence parity failed')
        errors[cadence+'-vs-resident']=float(np.max(np.abs(x-reference)))
    (root/'parity.json').write_text(json.dumps({'pass':True,'scope':'all states/rates/support/current; separate versus fused; three cadences; reset each repetition','max_abs':max(errors.values()),'comparisons':errors,'fixture':m},indent=2))

# Importable helpers for a separately authorized private-MPS allocation.
def partition(prefix, output, clients):
    """Split stable global order, retaining IDs and heterogeneous constants."""
    m=validate(prefix); output=pathlib.Path(output); output.mkdir(parents=True,exist_ok=True)
    ids=np.fromfile(str(prefix)+'.ids',dtype='<i8')
    states=np.fromfile(str(prefix)+'.states',dtype='<f8').reshape(m['states'],m['cells'])
    voltage=np.fromfile(str(prefix)+'.voltage',dtype='<f8').reshape(m['updates'],m['cells'])
    result=[]
    for client,index in enumerate(np.array_split(np.arange(m['cells']),clients)):
        if not len(index): raise ValueError('empty client')
        dest=output/f'client-{client}'; local=dict(m,cells=len(index));local['files']={}
        arrays={'states':states[:,index],'voltage':voltage[:,index],'constants':np.fromfile(str(prefix)+'.constants',dtype='<f8'),'ids':ids[index]}
        if pathlib.Path(str(prefix)+'.cell_constants').exists(): arrays['cell_constants']=np.fromfile(str(prefix)+'.cell_constants',dtype='<f8').reshape(m['cells'],m['constants'])[index]
        for name,a in arrays.items():
            a.tofile(str(dest)+'.'+name);local['files'][name]=sha(str(dest)+'.'+name)
        write_contract(dest,local)
        pathlib.Path(str(dest)+'.json').write_text(json.dumps(local,indent=2));validate(dest);result.append(dest)
    reassembled=np.concatenate([np.fromfile(str(d)+'.ids',dtype='<i8') for d in result])
    if not np.array_equal(ids,reassembled):raise ValueError('partition mapping failed')
    return result

def clients_run(binary,prefix,output,clients,cadence='resident',repeats=3):
    """Use already configured MPS; never starts/stops another service."""
    import csv
    output=pathlib.Path(output)
    if output.exists():raise RuntimeError('client output/barrier directory must be fresh')
    parts=partition(prefix,output,clients);m=validate(prefix)
    cpus=sorted(os.sched_getaffinity(0))
    if os.getenv('RL_ALLOCATED_CPUS'):
        cpus=[]
        for field in os.environ['RL_ALLOCATED_CPUS'].split(','):
            bounds=field.split('-');cpus.extend(range(int(bounds[0]),int(bounds[-1])+1))
        if not set(cpus).issubset(os.sched_getaffinity(0)):raise RuntimeError('allocated affinity mismatch')
    if len(cpus)<clients+1:raise RuntimeError('reserve a coordinator CPU and one allocated CPU per client')
    os.sched_setaffinity(0,{cpus[0]})
    gate=output/'barrier';procs=[];logs=[];release=[]
    try:
        for i,p in enumerate(parts):
            env=dict(os.environ,RL_REPLAY_GATE=str(gate),RL_REPLAY_CLIENT=str(i))
            log=open(output/f'client-{i}.csv','w');logs.append(log)
            procs.append(subprocess.Popen(['taskset','-c',str(cpus[i+1]),binary,str(validate(p)['cells']),str(m['updates']),str(repeats),'1',str(output/f'client-{i}.bin'),'fused',cadence,str(p)],stdout=log,env=env))
        for rep in range(repeats):
            deadline=time.monotonic()+300
            while not all(pathlib.Path(str(gate)+f'.ready.{i}.{rep}').exists() for i in range(clients)):
                if any(p.poll() is not None for p in procs) or time.monotonic()>deadline:raise RuntimeError('client barrier failed')
                time.sleep(.001)
            bindings=[{'client':i,'pid':p.pid,'actual':sorted(os.sched_getaffinity(p.pid)),'expected':[cpus[i+1]]} for i,p in enumerate(procs)]
            if any(b['actual']!=b['expected'] for b in bindings):raise RuntimeError('client actual affinity mismatch')
            pathlib.Path(output/f'actual-client-affinity-{rep}.json').write_text(json.dumps(bindings,indent=2))
            if os.getenv('CUDA_MPS_PIPE_DIRECTORY'):
                servers=subprocess.check_output(['nvidia-cuda-mps-control'],input='get_server_list\n',text=True)
                evidence={'servers_raw':servers,'expected_client_pids':[p.pid for p in procs],'client_lists':{},'server_affinities':{}}
                connected=set()
                for server in servers.split():
                    if server.isdigit():
                        evidence['server_affinities'][server]=sorted(os.sched_getaffinity(int(server)))
                        if os.getenv('RL_MPS_SERVICE_CPU') and evidence['server_affinities'][server]!=[int(os.environ['RL_MPS_SERVICE_CPU'])]:raise RuntimeError('private MPS server affinity mismatch')
                        raw=subprocess.check_output(['nvidia-cuda-mps-control'],input='get_client_list '+server+'\n',text=True)
                        evidence['client_lists'][server]=raw
                        connected.update(int(token) for token in raw.split() if token.isdigit())
                pathlib.Path(output/f'mps-active-clients-{rep}.json').write_text(json.dumps(evidence,indent=2))
                if not {p.pid for p in procs}.issubset(connected):raise RuntimeError('MPS simultaneous client PID evidence missing')
            release.append(time.monotonic_ns());pathlib.Path(str(gate)+f'.go.{rep}').touch()
        for p in procs:
            if p.wait(timeout=300):raise RuntimeError('client failed')
    finally:
        for p in procs:
            if p.poll() is None:p.terminate()
        for log in logs:log.close()
        os.sched_setaffinity(0,set(cpus))
    rows=[list(csv.DictReader(open(output/f'client-{i}.csv'))) for i in range(clients)]
    records=[]
    for rep in range(repeats):
        starts=[int(r[rep]['start_ns']) for r in rows];ends=[int(r[rep]['end_ns']) for r in rows]
        elapsed=(max(ends)-min(starts))/1e9
        records.append({'N':m['cells'],'Q':clients,'P':0,'G':1,'cpu_submitting_clients':clients,'cpu_coordinators':1,'repetition':rep,'common_seconds':elapsed,'global_cell_updates_s':m['cells']*m['updates']/elapsed,'start_skew_s':(max(starts)-min(starts))/1e9,'completion_tail_s':(max(ends)-min(ends))/1e9,'release_to_completion_s':(max(ends)-release[rep])/1e9,'affinity':cpus[:clients+1],'cadence':cadence,'grids_per_client':[int(r[rep]['grids']) for r in rows],'kernel_launches_global':sum(int(r[rep]['kernel_launches']) for r in rows),'d2d_voltage_staging_ops_global':sum(int(r[rep]['d2d_voltage_staging_ops']) for r in rows),'h2d_voltage_staging_ops_global':sum(int(r[rep]['h2d_voltage_staging_ops']) for r in rows),'d2h_current_ops_global':sum(int(r[rep]['d2h_current_ops']) for r in rows),'client_event_seconds':[float(r[rep]['event_seconds']) for r in rows],'cadence_semantics':'per-client completion; only repetition-boundary coordination','device_voltage_staging_ops_per_client':m['updates'] if cadence!='service' else 0})
    (output/'global.json').write_text(json.dumps(records,indent=2))
    # Reassemble complete observable contract, never sum overlapping event spans.
    blocks=[np.fromfile(output/f'client-{i}.bin',dtype='<f8') for i in range(clients)]
    offsets=[0]*clients;assembled=[]
    for slots in [m['states'],m['states'],m['support'],1]:
        matrices=[]
        for i,p in enumerate(parts):
            n=validate(p)['cells'];size=slots*n
            matrices.append(blocks[i][offsets[i]:offsets[i]+size].reshape(slots,n));offsets[i]+=size
        assembled.append(np.concatenate(matrices,axis=1).ravel())
    np.concatenate(assembled).tofile(output/'reassembled.bin')
    return records

if __name__=='__main__':main()
