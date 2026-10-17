#!/usr/bin/env python3
"""Require complete accepted-case snapshot/settings parity before replay interpretation."""
import json,pathlib,sys
from verify_propagation_parity import strict_parity
accepted=pathlib.Path(sys.argv[1]);diagnostic=pathlib.Path(sys.argv[2]);output=pathlib.Path(sys.argv[3])
a=json.loads((accepted/'result.json').read_text());b=json.loads((diagnostic/'result.json').read_text())
expected=[.011,.022,.033,.044,.055]
for result in [a,b]:
 times=[x['time_seconds'] for x in result['snapshots']]
 if not result['completed'] or len(times)!=len(expected) or any(abs(x-y)>1e-12 for x,y in zip(times,expected)):raise RuntimeError('incomplete accepted snapshot coverage')
for case in [accepted,diagnostic]:
 metadata=json.loads((case/'metadata.json').read_text())
 for key,value in {'ranks':24,'dt':25e-6,'substeps':4,'end':.055,'backend':'cuda','coupling':'godunov','integrator':'rushLarsen','rush_larsen_fusion':'off'}.items():
  if metadata.get(key)!=value:raise RuntimeError('accepted numerical setting mismatch '+key)
check=strict_parity(accepted,diagnostic,allow_library_difference=True);output.write_text(json.dumps(check,indent=2))
if not check['passed']:raise RuntimeError('diagnostic changed accepted solver outputs')
