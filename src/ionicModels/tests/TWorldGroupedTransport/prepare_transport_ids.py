#!/usr/bin/env python3
"""Export accepted OpenFOAM rank cell ordering for the MPI transport smoke."""
import argparse,hashlib,json,pathlib,sys
import numpy as np

def digest(path):return hashlib.sha256(pathlib.Path(path).read_bytes()).hexdigest()

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('case',type=pathlib.Path)
    parser.add_argument('output',type=pathlib.Path)
    parser.add_argument('--ranks',type=int,default=24)
    args=parser.parse_args()
    setup=pathlib.Path(__file__).resolve().parents[4]/'tutorials/electrophysiologyProtocols/ionicModelGPUBackendParity/setup'
    sys.path.insert(0,str(setup))
    import benchmark_single_gpu_mpi as mpi
    args.output.mkdir(parents=True,exist_ok=False)
    maps=[];manifest={'source_case':str(args.case.resolve()),'ranks':args.ranks,'cells':52500,'rank_maps':[]}
    for rank in range(args.ranks):
        source=args.case/f'processor{rank}/constant/polyMesh/cellProcAddressing'
        ids=np.asarray(mpi.scalar_list(source),dtype='<i8')
        if ids.ndim!=1 or len(ids)==0:raise RuntimeError(f'empty rank map {rank}')
        target=args.output/f'rank-{rank}.ids';ids.tofile(target)
        manifest['rank_maps'].append({'rank':rank,'cells':len(ids),'source':str(source),'source_sha256':digest(source),'export_sha256':digest(target)})
        maps.append(ids)
    combined=np.concatenate(maps)
    if combined.size!=52500 or not np.array_equal(np.sort(combined),np.arange(52500)):
        raise RuntimeError('accepted processor cell IDs are not a 52,500-cell bijection')
    (args.output/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    print('EXPORTED_ACCEPTED_IDS',len(maps),combined.size,min(map(len,maps)),max(map(len,maps)))

if __name__=='__main__':main()
