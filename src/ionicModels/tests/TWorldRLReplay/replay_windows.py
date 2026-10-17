#!/usr/bin/env python3
"""Validate exact solver-harvested windows; no throughput baseline claim."""
import json,pathlib,sys
import numpy as np
import run_replay as r
binary=sys.argv[1];fixtures=pathlib.Path(sys.argv[2]);output=pathlib.Path(sys.argv[3]);output.mkdir(exist_ok=False)
report={}
for prefix in sorted(fixtures.glob('*.json')):
 prefix=pathlib.Path(str(prefix)[:-5]);m=r.validate(prefix);expected=np.fromfile(str(prefix)+'.expected',dtype='<f8')
 if r.sha(str(prefix)+'.expected')!=m['expected_sha256']:raise RuntimeError('harvest expected contract changed')
 item={'physical_start_s':m['physical_start_s'],'provenance':m['provenance'],'comparisons':{},'voltage_range_mV':[]}
 voltage=np.fromfile(str(prefix)+'.voltage',dtype='<f8');item['voltage_range_mV']=[float(voltage.min()),float(voltage.max())]
 for mode in ['separate','fused','cpu']:
  dest=output/(prefix.name+'-'+mode+'.bin');r.run(binary,prefix,dest,mode,'resident',1);actual=np.fromfile(dest,dtype='<f8')
  if actual.shape!=expected.shape or not np.isfinite(actual).all():raise RuntimeError('invalid replay dimensions/finite output')
  error=np.abs(actual-expected);passed=bool(np.all(error<=1e-12+1e-10*np.abs(expected)))
  item['comparisons'][mode]={'pass':passed,'max_abs':float(error.max()),'failed_elements':int(np.count_nonzero(error>1e-12+1e-10*np.abs(expected)))}
  report[prefix.name]=item;(output/'parity.json').write_text(json.dumps(report,indent=2))
  if not passed:raise RuntimeError('harvest/replay contract mismatch '+prefix.name+' '+mode)
(output/'completed').write_text('ALL_HARVEST_REPLAY_CONTRACTS_PASS\n')
