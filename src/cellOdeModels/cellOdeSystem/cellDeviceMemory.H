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


#ifndef cellDeviceMemory_H
#define cellDeviceMemory_H

#include "labelList.H"
#include "scalarField.H"
#include "couplingSignal.H"
#include <vector>

namespace Foam
{

// Device arrays that the models of a population share: one signal row per
// coupling signal, the cells' pulse windows and a device copy of each block's
// point map. Built with CUDA only; the layout does not depend on the build.
class cellDeviceMemory
{
    label count_ = 0;
    double* signals_ = nullptr;
    double* pulses_ = nullptr;
    std::vector<int*> maps_;

public:
    //- Whether this build can hold device memory
    static bool available();

    cellDeviceMemory(label count, const std::vector<const labelList*>& maps);
    ~cellDeviceMemory();
    cellDeviceMemory(const cellDeviceMemory&) = delete;
    void operator=(const cellDeviceMemory&) = delete;

    double* signals() const { return signals_; }
    //- Point map of block b on the device, nullptr for the identity
    const int* map(size_t b) const { return maps_[b]; }
    //- Copy count host values to the row of signal s
    void upload(CouplingSignal s, const UList<scalar>& row) const;
    //- Copy the row of signal s to count host values
    void download(CouplingSignal s, UList<scalar>& row) const;
    //- Pulse windows (ms): count starts, then count ends
    const double* stimulusOn() const { return pulses_; }
    const double* stimulusOff() const { return pulses_ + count_; }
    void uploadPulses(const UList<scalar>& on, const UList<scalar>& off) const;
};

}

#endif
