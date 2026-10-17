// Diagnostic MPI transport scaffold for grouped ionic GPU ownership.
// This checks ownership, state seeding/snapshot and outer-step gather/scatter.
// The owner calculation is deliberately synthetic: no ODE or PDE is solved.
#include <mpi.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

namespace
{
void mpiCheck(int code, const char* call)
{
    if (code != MPI_SUCCESS) throw std::runtime_error(std::string("MPI failure: ")+call);
}

std::vector<std::int64_t> readIds(const std::string& path)
{
    std::ifstream file(path,std::ios::binary|std::ios::ate);
    if (!file) throw std::runtime_error("missing rank cell-ID map: "+path);
    const auto bytes=file.tellg();
    if (bytes<=0 || bytes%static_cast<std::streamoff>(sizeof(std::int64_t)))
        throw std::runtime_error("invalid rank cell-ID map size");
    std::vector<std::int64_t> ids(static_cast<std::size_t>(bytes)/sizeof(std::int64_t));
    file.seekg(0);file.read(reinterpret_cast<char*>(ids.data()),bytes);
    if (!file) throw std::runtime_error("cannot read rank cell-ID map");
    return ids;
}

class GroupTransport
{
    MPI_Comm comm_=MPI_COMM_NULL;
    int localRank_=0,groupRank_=0,groupSize_=0,globalRank_=0;
    int localN_=0,totalN_=0;
    std::vector<int> counts_,offsets_,stateCounts_,stateOffsets_;
    std::vector<std::int64_t> ids_;
public:
    GroupTransport(int groupSize,const std::vector<std::int64_t>& localIds):localN_(static_cast<int>(localIds.size()))
    {
        mpiCheck(MPI_Comm_rank(MPI_COMM_WORLD,&globalRank_),"world rank");
        int world=0;mpiCheck(MPI_Comm_size(MPI_COMM_WORLD,&world),"world size");
        if (groupSize<1 || world%groupSize) throw std::runtime_error("world size must be divisible by group size");
        mpiCheck(MPI_Comm_split(MPI_COMM_WORLD,globalRank_/groupSize,globalRank_,&comm_),"split");
        mpiCheck(MPI_Comm_rank(comm_,&localRank_),"group rank");
        mpiCheck(MPI_Comm_size(comm_,&groupSize_),"group size");
        counts_.resize(groupSize_);offsets_.resize(groupSize_);stateCounts_.resize(groupSize_);stateOffsets_.resize(groupSize_);
        mpiCheck(MPI_Allgather(&localN_,1,MPI_INT,counts_.data(),1,MPI_INT,comm_),"count gather");
        for (int i=0;i<groupSize_;++i)
        {
            offsets_[i]=totalN_;totalN_+=counts_[i];
            stateCounts_[i]=93*counts_[i];stateOffsets_[i]=93*offsets_[i];
        }
        if (!totalN_ || std::any_of(counts_.begin(),counts_.end(),[](int n){return n<=0;}))
            throw std::runtime_error("empty partition");
        if (localRank_==0) ids_.resize(totalN_);
        mpiCheck(MPI_Gatherv(localIds.data(),localN_,MPI_INT64_T,ids_.data(),counts_.data(),offsets_.data(),MPI_INT64_T,0,comm_),"ID gather");
        if (localRank_==0)
        {
            auto sorted=ids_;std::sort(sorted.begin(),sorted.end());
            if (std::adjacent_find(sorted.begin(),sorted.end())!=sorted.end())
                throw std::runtime_error("duplicate cell ID in owner group");
        }
    }
    ~GroupTransport(){if(comm_!=MPI_COMM_NULL)MPI_Comm_free(&comm_);}
    void close(){if(comm_!=MPI_COMM_NULL){mpiCheck(MPI_Comm_free(&comm_),"group close");}}
    bool owner() const{return localRank_==0;}
    int globalRank() const{return globalRank_;}
    int totalN() const{return totalN_;}
    int groupSize() const{return groupSize_;}
    const std::vector<std::int64_t>& ownerIds() const{return ids_;}
    std::vector<double> seedStates(const std::vector<double>& localAoS)
    {
        if (localAoS.size()!=static_cast<std::size_t>(93*localN_))throw std::runtime_error("seed shape");
        std::vector<double> owned(owner()?93*totalN_:0);
        mpiCheck(MPI_Gatherv(localAoS.data(),93*localN_,MPI_DOUBLE,owned.data(),stateCounts_.data(),stateOffsets_.data(),MPI_DOUBLE,0,comm_),"state seed");
        return owned;
    }
    std::vector<double> snapshotStates(const std::vector<double>& owned)
    {
        if(owner() && owned.size()!=static_cast<std::size_t>(93*totalN_))throw std::runtime_error("snapshot shape");
        std::vector<double> local(93*localN_);
        mpiCheck(MPI_Scatterv(owned.data(),stateCounts_.data(),stateOffsets_.data(),MPI_DOUBLE,local.data(),93*localN_,MPI_DOUBLE,0,comm_),"state snapshot");
        return local;
    }
    std::vector<double> gatherVoltage(const std::vector<double>& local)
    {
        if(local.size()!=static_cast<std::size_t>(localN_))throw std::runtime_error("voltage shape");
        std::vector<double> owned(owner()?totalN_:0);
        mpiCheck(MPI_Gatherv(local.data(),localN_,MPI_DOUBLE,owned.data(),counts_.data(),offsets_.data(),MPI_DOUBLE,0,comm_),"Vm gather");
        return owned;
    }
    std::vector<double> scatterCurrent(const std::vector<double>& owned)
    {
        if(owner() && owned.size()!=static_cast<std::size_t>(totalN_))throw std::runtime_error("current shape");
        std::vector<double> local(localN_);
        mpiCheck(MPI_Scatterv(owned.data(),counts_.data(),offsets_.data(),MPI_DOUBLE,local.data(),localN_,MPI_DOUBLE,0,comm_),"Iion scatter");
        return local;
    }
};
}

int main(int argc,char** argv)
{
    MPI_Init(&argc,&argv);
    try
    {
        if(argc!=4)throw std::runtime_error("usage: GroupedTransportSmoke group-size mapping-directory steps");
        const int groupSize=std::stoi(argv[1]),steps=std::stoi(argv[3]);
        if(steps<1)throw std::runtime_error("steps must be positive");
        int rank=0,world=0;MPI_Comm_rank(MPI_COMM_WORLD,&rank);MPI_Comm_size(MPI_COMM_WORLD,&world);
        const auto ids=readIds(std::string(argv[2])+"/rank-"+std::to_string(rank)+".ids");
        GroupTransport transport(groupSize,ids);
        std::vector<double> localSeed(ids.size()*93);
        for(std::size_t i=0;i<ids.size();++i)
            // Integers below 2^53 make the later strict snapshot equality meaningful.
            for(int s=0;s<93;++s)localSeed[93*i+s]=double(ids[i])*128.0+double(s);
        auto ownerStates=transport.seedStates(localSeed);
        if(transport.owner())
            for(int i=0;i<transport.totalN();++i)
                for(int s=0;s<93;++s)
                    if(ownerStates[93*i+s]!=double(transport.ownerIds()[i])*128.0+double(s))
                        throw std::runtime_error("state seed order mismatch");
        const double start=MPI_Wtime();
        for(int step=0;step<steps;++step)
        {
            std::vector<double> localVm(ids.size());
            for(std::size_t i=0;i<ids.size();++i)localVm[i]=double(ids[i])*0.001+step;
            auto ownerVm=transport.gatherVoltage(localVm);
            std::vector<double> ownerCurrent;
            if(transport.owner())
            {
                ownerCurrent.resize(ownerVm.size());
                for(std::size_t i=0;i<ownerVm.size();++i)
                {
                    const double expectedVm=double(transport.ownerIds()[i])*0.001+step;
                    if(ownerVm[i]!=expectedVm)throw std::runtime_error("Vm/ID order mismatch");
                    ownerCurrent[i]=2*ownerVm[i]+double(transport.ownerIds()[i])*1e-6+step*1e-3;
                }
                for(double& x:ownerStates)x+=1;
            }
            auto localCurrent=transport.scatterCurrent(ownerCurrent);
            for(std::size_t i=0;i<ids.size();++i)
                if(localCurrent[i]!=2*localVm[i]+double(ids[i])*1e-6+step*1e-3)
                    throw std::runtime_error("Iion/ID return mismatch");
            // A world collective stands in for the solver's global PDE dependency.
            // It does not implement or time the real PDE solve.
            double localSum=std::accumulate(localCurrent.begin(),localCurrent.end(),0.0),globalSum=0;
            mpiCheck(MPI_Allreduce(&localSum,&globalSum,1,MPI_DOUBLE,MPI_SUM,MPI_COMM_WORLD),"mock PDE collective");
            if(!std::isfinite(globalSum))throw std::runtime_error("nonfinite mock PDE sum");
        }
        auto snapshot=transport.snapshotStates(ownerStates);
        for(std::size_t i=0;i<ids.size();++i)
            for(int s=0;s<93;++s)
                if(snapshot[93*i+s]!=localSeed[93*i+s]+steps)
                    throw std::runtime_error("state snapshot return mismatch");
        double localTime=MPI_Wtime()-start,maxTime=0;
        mpiCheck(MPI_Allreduce(&localTime,&maxTime,1,MPI_DOUBLE,MPI_MAX,MPI_COMM_WORLD),"timing reduce");
        if(rank==0)std::cout<<"GROUPED_TRANSPORT_PASS world="<<world
            <<" group_size="<<transport.groupSize()<<" steps="<<steps
            <<" max_transport_and_mock_collective_seconds="<<maxTime<<'\n';
        transport.close();
        MPI_Finalize();return 0;
    }
    catch(const std::exception& error)
    {
        int rank=0;MPI_Comm_rank(MPI_COMM_WORLD,&rank);
        std::cerr<<"rank="<<rank<<" "<<error.what()<<'\n';
        MPI_Abort(MPI_COMM_WORLD,1);return 1;
    }
}
