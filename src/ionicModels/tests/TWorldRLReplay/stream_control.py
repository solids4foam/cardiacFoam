#!/usr/bin/env python3
"""Bounded four-stream control using the exact harvested replay contract."""
import argparse,csv,json,os,pathlib,statistics,subprocess,time
import numpy as np
import run_replay as r
ORGS={'big_grid':(1,1,0),'serial_partitioned_grids':(1,4,0),'four_streams':(1,4,4)}

def compare(actual,expected):
 x=np.fromfile(actual,dtype='<f8');y=np.fromfile(expected,dtype='<f8')
 if x.shape!=y.shape or not np.isfinite(x).all() or np.any(np.abs(x-y)>1e-12+1e-10*np.abs(y)):raise RuntimeError('organization mapped state/rate/support/current contract parity failed')
 errors={};offset=0
 for name,slots in [('states',93),('rates',93),('support',89),('current',1)]:
  size=slots*52500;errors[name]=float(np.max(np.abs(x[offset:offset+size]-y[offset:offset+size])));offset+=size
 return errors

def prune_validated_scratch(dest,errors):
    # Parent-authorized cleanup only of reproducible owned, successfully validated outputs.
    allowed_suffixes={'.states','.voltage','.constants','.ids','.cell_constants'}
    owned=[]
    for path in dest.iterdir():
        if path.name=='reassembled.bin' or (path.name.startswith('client-') and (path.suffix=='.bin' or path.suffix in allowed_suffixes)):
            owned.append(path)
    manifest={'parity_pass':True,'per_contract_max_abs':errors,'files':{p.name:{'sha256':r.sha(p),'bytes':p.stat().st_size} for p in owned},'cleanup':'Only owned successfully validated derived arrays removed; original fixture/expected and failed outputs retained.'}
    (dest/'validated-scratch-manifest.json').write_text(json.dumps(manifest,indent=2))
    for path in owned:
        if path.resolve().parent!=dest.resolve():raise RuntimeError('scratch cleanup ownership mismatch')
        path.unlink()

def main():
 p=argparse.ArgumentParser();p.add_argument('binary');p.add_argument('fixtures');p.add_argument('output');a=p.parse_args();out=pathlib.Path(a.output);out.mkdir(exist_ok=False)
 fixtures=sorted([pathlib.Path(str(q)[:-5]) for q in pathlib.Path(a.fixtures).glob('*.json')],key=lambda q:r.validate(q)['physical_start_s'])
 records=[];parity=[]
 # Meaningful new organization correctness gates precede every retained sample.
 for fixture in fixtures:
  m=r.validate(fixture)
  if m['cells']!=52500 or m['updates']!=32:raise RuntimeError('bounded fixture geometry changed')
  if r.sha(str(fixture)+'.expected')!=m['expected_sha256']:raise RuntimeError('expected contract changed')
  for cadence in ['resident','completion','service']:
   for organization,(clients,grids,streams) in ORGS.items():
     os.environ['RL_REPLAY_GRIDS']=str(grids)
     if streams:os.environ['RL_REPLAY_STREAMS']=str(streams)
     else:os.environ.pop('RL_REPLAY_STREAMS',None)
     dest=out/f'gate-{fixture.name}-{cadence}-{organization}'
     r.clients_run(a.binary,fixture,dest,clients,cadence,repeats=1)
     error=compare(dest/'reassembled.bin',str(fixture)+'.expected')
     parity.append({'window':fixture.name,'cadence':cadence,'organization':organization,'per_contract_max_abs':error,'max_abs':max(error.values()),'pass':True})
     (out/'parity-gates.json').write_text(json.dumps(parity,indent=2))
     prune_validated_scratch(dest,error)
 # Three rotating-order paired repetitions; each independent arm discards one warmup.
 for fixture in fixtures:
  for cadence in ['resident','completion','service']:
   for pair in range(3):
    order=list(ORGS);order=order[pair:]+order[:pair]
    for organization in order:
     clients,grids,streams=ORGS[organization];os.environ['RL_REPLAY_GRIDS']=str(grids)
     if streams:os.environ['RL_REPLAY_STREAMS']=str(streams)
     else:os.environ.pop('RL_REPLAY_STREAMS',None)
     dest=out/f'{fixture.name}-{cadence}-pair{pair}-{organization}'
     gpu=subprocess.check_output(['nvidia-smi','--query-gpu=uuid,name,driver_version,pstate,clocks.current.sm,clocks.current.memory,power.draw,temperature.gpu','--format=csv'],text=True)
     (out/'gpu-observations.log').open('a').write(f'{time.time_ns()} {dest.name}\n'+gpu)
     record=r.clients_run(a.binary,fixture,dest,clients,cadence,repeats=1)[0]
     error=compare(dest/'reassembled.bin',str(fixture)+'.expected')
     record.update(window=fixture.name,physical_start_s=r.validate(fixture)['physical_start_s'],pair=pair,organization=organization,order=order,max_abs=max(error.values()),per_contract_max_abs=error,parity_pass=True,timing_eligible=record['common_seconds']>=.1,method='float64 fused RL 4substeps',organization_semantics='four nonblocking CUDA streams; diagnostic wrappers' if streams else 'default-stream serial partitioned grids' if grids>1 else 'one large grid',voltage_bytes_global_per_sample=52500*32*8,cpu_reserved=len(os.sched_getaffinity(0)),stream_count=streams)
     records.append(record);(out/'records.json').write_text(json.dumps(records,indent=2))
     prune_validated_scratch(dest,error)
 summarize(out,records)

def summarize(out,records):
 summary=[]
 for window in sorted({r['window'] for r in records},key=lambda w:next(x['physical_start_s'] for x in records if x['window']==w)):
  for cadence in ['resident','completion','service']:
   rows=[r for r in records if r['window']==window and r['cadence']==cadence]
   for org in ORGS:
    samples=[r for r in rows if r['organization']==org];base={r['pair']:r for r in rows if r['organization']=='big_grid'}
    ratios=[r['common_seconds']/base[r['pair']]['common_seconds'] for r in samples]
    summary.append({'window':window,'cadence':cadence,'organization':org,'median_seconds':statistics.median(r['common_seconds'] for r in samples),'median_cell_updates_s':statistics.median(r['global_cell_updates_s'] for r in samples),'paired_time_ratios_vs_big':ratios,'median_time_ratio_vs_big':statistics.median(ratios),'all_samples_at_least_100ms':all(r['timing_eligible'] for r in samples),'sample_seconds':[r['common_seconds'] for r in samples]})
 (out/'summary.json').write_text(json.dumps(summary,indent=2))
 with (out/'summary.csv').open('w') as f:
  w=csv.DictWriter(f,fieldnames=summary[0].keys());w.writeheader();w.writerows(summary)
 text=['# Four-stream replay control','Three rotating-order repetitions in one shared-node allocation; engineering screen, no independent statistical confidence claim.','All organizations match harvested full contracts. Resident includes one D2D voltage row/grid/update. Four-stream mode uses diagnostic explicit-stream launch wrappers around byte-identical frozen kernel bodies; this is not the unchanged production binary path. Completion/service has a per-update stream join in the four-stream arm; no outer-update global MPI/PDE barrier. Four-stream service uses pinned host buffers with asynchronous H2D/D2H copies; serial baseline uses blocking pageable copies. Historical four-client MPS results from job 10408 are a separate-allocation reference, not paired with these samples.','', '|Window|Cadence|Organization|Median seconds|Paired ratio vs big grid|','|---|---|---|---:|---:|']
 for row in summary:text.append(f"|{row['window']}|{row['cadence']}|{row['organization']}|{row['median_seconds']:.6f}|{row['median_time_ratio_vs_big']:.3f}|")
 if not all(r['timing_eligible'] for r in records):text+=['','At least one sample is shorter than100ms; screening is incomplete for those cells. Do not select an optimization from that group.']
 text+=['','A group difference does not name an arithmetic/register/MPS bottleneck. No production default/kernel change or broader sweep is authorized by this report alone.']
 (out/'REPORT.md').write_text('\n'.join(text)+'\n')
 try:
  import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
  fig,axes=plt.subplots(1,3,figsize=(15,4),sharey=True)
  windows=sorted({r['window'] for r in summary},key=lambda w:next(x['physical_start_s'] for x in records if x['window']==w))
  for ax,cadence in zip(axes,['resident','completion','service']):
   for org in ORGS:
    vals=[next(r['median_cell_updates_s'] for r in summary if r['window']==window and r['cadence']==cadence and r['organization']==org) for window in windows]
    ax.plot(windows,vals,'o-',label=org)
   ax.set_title(cadence+' (per-client cadence)');ax.set_ylabel('Global cell outer-updates/s');ax.tick_params(axis='x',rotation=30)
  axes[-1].legend();fig.tight_layout();fig.savefig(out/'batch-client-screen.png',dpi=160)
 except ImportError:(out/'plot-unavailable.txt').write_text('matplotlib unavailable; raw tables retained\n')
if __name__=='__main__':main()
