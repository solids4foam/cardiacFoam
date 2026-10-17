#!/usr/bin/env python3
"""Reassemble exact diagnostic captures using accepted mesh cell addressing."""
import argparse,json,pathlib,sys
import numpy as np
import run_replay as replay

def main():
 p=argparse.ArgumentParser();p.add_argument('capture');p.add_argument('case');p.add_argument('output');p.add_argument('--ranks',type=int,default=24);a=p.parse_args()
 case=pathlib.Path(a.case);capture=pathlib.Path(a.capture);output=pathlib.Path(a.output);output.mkdir(parents=True,exist_ok=False)
 setup=pathlib.Path(__file__).resolve().parents[4]/'tutorials/electrophysiologyProtocols/ionicModelGPUBackendParity/setup';sys.path.insert(0,str(setup));import benchmark_single_gpu_mpi as mpi
 maps=[np.asarray(mpi.scalar_list(case/f'processor{i}/constant/polyMesh/cellProcAddressing'),dtype=np.int64) for i in range(a.ranks)] if a.ranks>1 else [np.arange(52500)]
 if not np.array_equal(np.sort(np.concatenate(maps)),np.arange(52500)):raise ValueError('nonbijective global cell mapping')
 for window in [0,80,1000,2000]:
  state=np.empty((93,52500));voltage=np.empty((32,52500));expected={name:np.empty((slots,52500)) for name,slots in [('states',93),('rates',93),('support',89),('current',1)]}
  common=None;uniform=None;heterogeneous=np.empty((52500,274));any_hetero=False;all_hetero=True;hashes={}
  for rank,index in enumerate(maps):
   prefix=capture/f'rank-{rank}-window-{window}'
   for suffix in ['.capture','.times','.constants']:
    hashes[str(prefix)+suffix]=replay.sha(str(prefix)+suffix)
   if a.ranks>1:
    address=case/f'processor{rank}/constant/polyMesh/cellProcAddressing';hashes[str(address)]=replay.sha(address)
   c=list(map(float,pathlib.Path(str(prefix)+'.capture').read_text().split()));n=int(c[0]);values=c[1:]
   if n!=len(index) or len(values)!=10:raise ValueError('model/local mesh coverage or contract mismatch')
   if common is None:common=values
   if common!=values:raise ValueError('rank time/stimulus mismatch')
   times=np.loadtxt(str(prefix)+'.times');wanted=window*25e-6+np.arange(32)*25e-6
   if times.shape!=(32,) or not np.allclose(times,wanted,rtol=0,atol=1e-13):raise ValueError('capture step alignment mismatch')
   def load(name,slots):
    path=str(prefix)+name;x=np.fromfile(path,dtype='<f8')
    if x.size!=slots*n or not np.isfinite(x).all():raise ValueError('invalid capture '+path)
    hashes[path]=replay.sha(path);return x.reshape(slots,n)
   state[:,index]=load('.states',93);voltage[:,index]=load('.voltage',32)
   constants=np.fromfile(str(prefix)+'.constants',dtype='<f8')
   if constants.size!=274 or not np.isfinite(constants).all():raise ValueError('invalid constants')
   if uniform is None:uniform=constants
   if not np.array_equal(uniform,constants):raise ValueError('rank uniform constants mismatch')
   has=pathlib.Path(str(prefix)+'.cell_constants').exists();any_hetero|=has;all_hetero&=has
   if has:
    hashes[str(prefix)+'.cell_constants']=replay.sha(str(prefix)+'.cell_constants')
    cc=np.fromfile(str(prefix)+'.cell_constants',dtype='<f8')
    if cc.size!=n*274 or not np.isfinite(cc).all():raise ValueError('invalid cell constants')
    heterogeneous[index]=cc.reshape(n,274)
   for name,slots in [('states',93),('rates',93),('support',89),('current',1)]:expected[name][:,index]=load('.expected.'+name,slots)
  if any_hetero!=all_hetero:raise ValueError('inconsistent heterogeneous capture')
  start,dt,sub,stimstart,period,duration,amplitude,s2,n1,n2=common
  dest=output/f'window-{window}';arrays={'states':state,'constants':uniform,'voltage':voltage,'ids':np.arange(52500,dtype='<i8')}
  if any_hetero:arrays['cell_constants']=heterogeneous
  for name,x in arrays.items():x.tofile(str(dest)+'.'+name)
  np.concatenate([expected[name].ravel() for name in ['states','rates','support','current']]).tofile(str(dest)+'.expected')
  metadata={'version':2,'model':'TWorld','precision':'float64','cells':52500,'updates':32,'states':93,'constants':274,'voltage_state':0,'support':89,'layout':'state-major','time_unit':'ms','voltage_unit':'mV','physical_start_s':start,'outer_dt_s':dt,'substeps':int(sub),'stimulus':{'start_ms':stimstart,'period_ms':period,'duration_ms':duration,'amplitude':amplitude,'period_s2_ms':s2,'nStim1':int(n1),'nStim2':int(n2)},'provenance':'Exact staged pre-ODE full-field capture from accepted-settings 55ms diagnostic rerun; no probe interpolation.','source_case':str(case),'source_case_metadata_sha256':replay.sha(case/'metadata.json'),'capture_files':hashes,'capture_manifest_sha256':replay.sha(capture.parent/'diagnostic-source/capture-manifest.json'),'library_sha256':replay.sha(capture.parent/'lib/libionicModels.so'),'expected_sha256':replay.sha(str(dest)+'.expected'),'files':{name:replay.sha(str(dest)+'.'+name) for name in arrays}}
  replay.write_contract(dest,metadata);pathlib.Path(str(dest)+'.json').write_text(json.dumps(metadata,indent=2));replay.validate(dest)
if __name__=='__main__':main()
