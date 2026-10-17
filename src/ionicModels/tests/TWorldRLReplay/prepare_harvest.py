#!/usr/bin/env python3
"""Generate a diagnostic source copy; never edit production sources/libraries."""
import argparse,hashlib,json,pathlib,shutil
PRE=r'''
    // DIAGNOSTIC COPY ONLY: exact staged pre-ODE inputs; no numerical changes.
    const char* replayRoot=std::getenv("CARDIAC_REPLAY_CAPTURE");
    const long replayStep=std::llround(stepStartTime/0.000025);
    const long replayStarts[]={0,80,1000,2000};
    long replayWindow=-1;
    for(long begin:replayStarts) if(replayStep>=begin && replayStep<begin+32) replayWindow=begin;
    std::string replayPrefix;
    auto replayWrite=[&](const std::string& name,const double* pointer,std::size_t count,bool device,bool append=false)
    {
        std::vector<double> data(count);
        if(device) {
            if(cudaMemcpy(data.data(),pointer,count*sizeof(double),cudaMemcpyDeviceToHost)!=cudaSuccess)
                throw std::runtime_error("replay diagnostic download failed");
        } else std::copy(pointer,pointer+count,data.begin());
        for(double value:data) if(!std::isfinite(value)) throw std::runtime_error("nonfinite harvest");
        std::ofstream out(replayPrefix+name,std::ios::binary|(append?std::ios::app:std::ios::trunc));
        out.write(reinterpret_cast<const char*>(data.data()),count*sizeof(double));
        if(!out) throw std::runtime_error("replay diagnostic write failed");
    };
    if(replayRoot && replayWindow>=0)
    {
        if(solveVm || useVmExtrapolant || useEulerIntegrator() || nSub!=4 || std::abs(deltaT-0.000025)>1e-14)
            throw std::runtime_error("unsupported replay harvest semantics");
        replayPrefix=std::string(replayRoot)+"/rank-"+std::to_string(Foam::Pstream::myProcNo())+"-window-"+std::to_string(replayWindow);
        if(replayStep==replayWindow)
        {
            replayWrite(".states",cuda_.d_states,std::size_t(N)*NUM_STATES,true);
            replayWrite(".constants",CONSTANTS_.cdata(),NUM_CONSTANTS,false);
            if(hasHeterogeneousConstants()) replayWrite(".cell_constants",flattenedCellConstants.cdata(),std::size_t(N)*NUM_CONSTANTS,false);
            std::ofstream contract(replayPrefix+".capture");contract.precision(17);
            contract<<N<<" "<<stepStartTime<<" "<<deltaT<<" "<<nSub<<" "
                <<stimulusPOD_.stimStart<<" "<<stimulusPOD_.stimPeriodS1<<" "
                <<stimulusPOD_.stimDuration<<" "<<stimulusPOD_.stimAmplitude<<" "
                <<stimulusPOD_.stimPeriodS2<<" "<<stimulusPOD_.nStim1<<" "<<stimulusPOD_.nStim2<<"\n";
        }
        replayWrite(".voltage",cuda_.d_states+std::size_t(v)*N,N,true,replayStep!=replayWindow);
        std::ofstream times(replayPrefix+".times",replayStep==replayWindow?std::ios::trunc:std::ios::app);
        times.precision(17);times<<stepStartTime<<"\n";
    }
'''
POST=r'''
    if(replayRoot && replayWindow>=0 && replayStep==replayWindow+31)
    {
        replayWrite(".expected.states",cuda_.d_states,std::size_t(N)*NUM_STATES,true);
        replayWrite(".expected.rates",cuda_.d_rates,std::size_t(N)*NUM_STATES,true);
        replayWrite(".expected.support",cuda_.d_support,std::size_t(N)*NUM_TWORLD_BATCH_SUPPORT,true);
        replayWrite(".expected.current",cuda_.d_Im,N,true);
    }
'''
def main():
 p=argparse.ArgumentParser();p.add_argument('repo');p.add_argument('output');a=p.parse_args();repo=pathlib.Path(a.repo);out=pathlib.Path(a.output)
 if out.exists():raise FileExistsError(out)
 shutil.copytree(repo/'src/ionicModels',out/'src/ionicModels',ignore=shutil.ignore_patterns('lnInclude','linux64*','__pycache__'))
 # Relative genericWriter includes stay local; build only ionicModels, link existing isolated dependency libs.
 shutil.copytree(repo/'src/genericWriter',out/'src/genericWriter',ignore=shutil.ignore_patterns('linux64*','__pycache__'))
 shutil.copytree(repo/'src/couplingModels',out/'src/couplingModels',ignore=shutil.ignore_patterns('linux64*','__pycache__'))
 source=out/'src/ionicModels/TWorldBatched/TWorldBatched.C';original=source.read_text()
 text=original.replace('#include <cuda_runtime.h>','#include <cuda_runtime.h>\n#include <fstream>\n#include <algorithm>\n#include "Pstream.H"\n#include <vector>\n#include <string>\n#include <stdexcept>\n#include <cstdlib>\n#include <cmath>')
 needle='    stateUpload.stop();\n';assert text.count(needle)==1;text=text.replace(needle,needle+PRE)
 needle='    cuda_.downloadIm(Im.data(), static_cast<std::size_t>(N));\n';assert text.count(needle)==1;text=text.replace(needle,needle+POST)
 source.write_text(text)
 manifest={'source':str(repo),'production_file_sha256':hashlib.sha256(original.encode()).hexdigest(),'diagnostic_file_sha256':hashlib.sha256(text.encode()).hexdigest(),'patcher_sha256':hashlib.sha256(pathlib.Path(__file__).read_bytes()).hexdigest(),'scope':'host capture only, before first RHS and after final current before PDE'}
 (out/'capture-manifest.json').write_text(json.dumps(manifest,indent=2))
if __name__=='__main__':main()
