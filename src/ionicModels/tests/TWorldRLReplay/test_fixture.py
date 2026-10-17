#!/usr/bin/env python3
"""CPU-only rejection/partition tests using a previously exported rest seed."""
import argparse,copy,json,pathlib
import numpy as np
import run_replay as r
p=argparse.ArgumentParser();p.add_argument('seed');p.add_argument('output');a=p.parse_args();root=pathlib.Path(a.output);root.mkdir(exist_ok=False)
seed=np.fromfile(a.seed,dtype='<f8');prefix=root/'control';cells=257
arrays={'states':np.repeat(seed[:93,None],cells,axis=1),'constants':seed[93:],'voltage':np.tile(np.array([-86.,-30.,20.,-5.])[np.arange(cells)%4],(8,1)),'ids':np.arange(cells,dtype='<i8')}
for n,x in arrays.items():x.tofile(str(prefix)+'.'+n)
m={'version':2,'model':'TWorld','precision':'float64','cells':cells,'updates':8,'states':93,'constants':274,'voltage_state':0,'support':89,'layout':'state-major','time_unit':'ms','voltage_unit':'mV','physical_start_s':0.,'outer_dt_s':25e-6,'substeps':4,'stimulus':{'start_ms':0.,'period_ms':1.,'duration_ms':.02,'amplitude':1.,'period_s2_ms':0.,'nStim1':1,'nStim2':0},'files':{n:r.sha(str(prefix)+'.'+n) for n in arrays},'provenance':'CPU validation only; synthetic'}
r.write_contract(prefix,m);meta=pathlib.Path(str(prefix)+'.json');meta.write_text(json.dumps(m));r.validate(prefix);report={}
for key,bad in [('version',3),('layout','cell-major'),('voltage_state',1),('states',92),('constants',273),('support',88),('time_unit','s'),('outer_dt_s',.00005),('substeps',5),('physical_start_s',float('nan')),('cells',0)]:
 x=copy.deepcopy(m);x[key]=bad;meta.write_text(json.dumps(x))
 try:r.validate(prefix);raise AssertionError('accepted '+key)
 except ValueError:report['reject_'+key]=True
meta.write_text(json.dumps(m))
x=copy.deepcopy(m);x['stimulus']['amplitude']=2.;meta.write_text(json.dumps(x))
try:r.validate(prefix);raise AssertionError('accepted mismatched stimulus contract')
except ValueError:report['reject_metadata_stimulus_mismatch']=True
meta.write_text(json.dumps(m))
parts=r.partition(prefix,root/'partition',4)
joined=np.concatenate([np.fromfile(str(q)+'.states',dtype='<f8').reshape(93,r.validate(q)['cells']) for q in parts],axis=1)
assert np.array_equal(joined,arrays['states']);report['full_state_partition_reassembly']=True
# Explicitly support genuine nonzero physical start and actual stimulus.
x=copy.deepcopy(m);x['physical_start_s']=.025;x['stimulus']['amplitude']=0.;r.write_contract(prefix,x);meta.write_text(json.dumps(x));r.validate(prefix);report['accept_actual_start_stimulus']=True
# Hash-consistent trailing byte must still fail dimensions.
path=pathlib.Path(str(prefix)+'.states');path.write_bytes(path.read_bytes()+b'!');x['files']['states']=r.sha(path);meta.write_text(json.dumps(x))
try:r.validate(prefix);raise AssertionError('accepted trailing byte')
except ValueError:report['reject_trailing_byte']=True
(root/'test-results.json').write_text(json.dumps(report,indent=2));print(json.dumps(report))
