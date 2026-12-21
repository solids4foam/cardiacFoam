/*---------------------------------------------------------------------------*\
License
    This file is part of cardiacFoam.

    cardiacFoam is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation, either version 3 of the License, or (at your
    option) any later version.

    cardiacFoam is distributed in the hope that it will be useful, but
    WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
    General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with cardiacFoam.  If not, see <http://www.gnu.org/licenses/>.

\*---------------------------------------------------------------------------*/


#include "cellDeviceMemory.H"
#include "error.H"
#ifdef HAS_CUDA
#include <cuda_runtime.h>
#endif

namespace Foam
{

#ifdef HAS_CUDA

static void cellDeviceCheck(const cudaError_t status, const char* what)
{
    if (status != cudaSuccess)
    {
        FatalErrorInFunction << "CUDA error in " << what << ": "
            << cudaGetErrorString(status) << exit(FatalError);
    }
}

bool cellDeviceMemory::available()
{
    return true;
}

cellDeviceMemory::cellDeviceMemory
(
    label count, const std::vector<const labelList*>& maps
)
:
    count_(count),
    maps_(maps.size(), nullptr)
{
    if (!count_) return;
    cellDeviceCheck
    (
        cudaMalloc(&signals_, sizeof(double)*count_*nCouplingSignals),
        "signal rows"
    );
    cellDeviceCheck
    (
        cudaMemset(signals_, 0, sizeof(double)*count_*nCouplingSignals),
        "signal rows"
    );
    cellDeviceCheck
    (
        cudaMalloc(&pulses_, sizeof(double)*2*count_), "pulse windows"
    );
    for (size_t b=0; b<maps.size(); ++b)
    {
        if (!maps[b]) continue;
        std::vector<int> points(count_);
        for (label i=0; i<count_; ++i) points[i] = (*maps[b])[i];
        cellDeviceCheck(cudaMalloc(&maps_[b], sizeof(int)*count_), "point map");
        cellDeviceCheck
        (
            cudaMemcpy
            (
                maps_[b], points.data(), sizeof(int)*count_,
                cudaMemcpyHostToDevice
            ),
            "point map"
        );
    }
}

cellDeviceMemory::~cellDeviceMemory()
{
    cudaFree(signals_);
    cudaFree(pulses_);
    for (int* m : maps_) cudaFree(m);
}

void cellDeviceMemory::upload(CouplingSignal s, const UList<scalar>& row) const
{
    if (!count_) return;
    cellDeviceCheck
    (
        cudaMemcpy
        (
            signals_ + int(s)*count_, row.cdata(), sizeof(double)*count_,
            cudaMemcpyHostToDevice
        ),
        "signal upload"
    );
}

void cellDeviceMemory::download(CouplingSignal s, UList<scalar>& row) const
{
    if (!count_) return;
    cellDeviceCheck
    (
        cudaMemcpy
        (
            row.data(), signals_ + int(s)*count_, sizeof(double)*count_,
            cudaMemcpyDeviceToHost
        ),
        "signal download"
    );
}

void cellDeviceMemory::uploadPulses
(
    const UList<scalar>& on, const UList<scalar>& off
) const
{
    if (!count_) return;
    const UList<scalar>* rows[2] = {&on, &off};
    for (int r=0; r<2; ++r)
    {
        cellDeviceCheck
        (
            cudaMemcpy
            (
                pulses_ + r*count_, rows[r]->cdata(), sizeof(double)*count_,
                cudaMemcpyHostToDevice
            ),
            "pulse upload"
        );
    }
}

#else

bool cellDeviceMemory::available()
{
    return false;
}

cellDeviceMemory::cellDeviceMemory(label, const std::vector<const labelList*>&)
{}

cellDeviceMemory::~cellDeviceMemory()
{}

void cellDeviceMemory::upload(CouplingSignal, const UList<scalar>&) const
{}

void cellDeviceMemory::download(CouplingSignal, UList<scalar>&) const
{}

void cellDeviceMemory::uploadPulses(const UList<scalar>&, const UList<scalar>&) const
{}

#endif

}
