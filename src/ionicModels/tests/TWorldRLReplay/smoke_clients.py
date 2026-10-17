#!/usr/bin/env python3
"""Run only after serial replay parity, in an allocation-owned private MPS."""
import json, pathlib, sys
import numpy as np
import run_replay as r
binary=sys.argv[1];root=pathlib.Path(sys.argv[2]);prefix=root/'smoke/fixture'
m=r.validate(prefix);reference=np.fromfile(root/'smoke/resident-fused.bin',dtype='<f8')
summary={}
for cadence in ['resident','completion','service']:
    for clients in [1,4]:
        out=root/f'mps-{cadence}-{clients}'
        records=r.clients_run(binary,prefix,out,clients,cadence)
        result=np.fromfile(out/'reassembled.bin',dtype='<f8')
        if result.shape!=reference.shape or not np.isfinite(result).all() or np.any(np.abs(result-reference)>1e-12+1e-10*np.abs(reference)):raise RuntimeError('multi-client reassembly parity failed')
        summary[f'{cadence}-{clients}']={'pass':True,'max_abs':float(np.max(np.abs(result-reference))),'records':records,'screen':'short functionality sample; no performance conclusion'}
# Constructed heterogeneous sodium conductance control and explicit host mutation/reupload.
for control,factor in [('heterogeneous',1.),('mutated',1.1)]:
    dest=root/control;dest.mkdir();p=r.fixture(binary,dest,m['cells'],m['updates']);meta=r.validate(p)
    constants=np.fromfile(str(p)+'.constants',dtype='<f8')
    cc=np.tile(constants,(m['cells'],1));cc[:,meta['mutation_constant']]*=factor*(1.+.01*(np.arange(m['cells'])%3))
    cc.tofile(str(p)+'.cell_constants');meta['files']['cell_constants']=r.sha(str(p)+'.cell_constants');meta['provenance']+=' Heterogeneous AC_GNa control; factor '+str(factor)
    pathlib.Path(str(p)+'.json').write_text(json.dumps(meta,indent=2))
    for mode in ['separate','fused']:r.run(binary,p,dest/(mode+'.bin'),mode,'resident',3)
    x=np.fromfile(dest/'separate.bin',dtype='<f8');y=np.fromfile(dest/'fused.bin',dtype='<f8')
    if not np.isfinite(x).all() or not np.isfinite(y).all() or np.any(np.abs(x-y)>1e-12+1e-10*np.abs(x)):raise RuntimeError('heterogeneous parity failed')
    summary[control]={'pass':True,'max_abs':float(np.max(np.abs(x-y))),'scope':'fresh resident upload; not mutation of a production cache'}
x=np.fromfile(root/'heterogeneous/fused.bin',dtype='<f8');y=np.fromfile(root/'mutated/fused.bin',dtype='<f8')
if np.array_equal(x,y):raise RuntimeError('parameter mutation had no observable effect')
summary['mutation_effect_max_abs']=float(np.max(np.abs(x-y)))
(root/'smoke-summary.json').write_text(json.dumps(summary,indent=2))
