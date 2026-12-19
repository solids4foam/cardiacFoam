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

Description
    Per-family I/O metadata shared between the ionicModel base
    and downstream output consumers.

Author
    Simao Nieto de Castro, UCD.
\*---------------------------------------------------------------------------*/

#ifndef ionicModelFamilyInfo_H
#define ionicModelFamilyInfo_H

#include "label.H"
#include "scalar.H"
#include "ionicModelIO.H"

namespace Foam
{

struct ionicModelFamilyInfo
{
    label nConstants;
    label nStates;
    label nAlgebraics;
    const char* const* constantNames;
    const char* const* stateNames;
    const char* const* algebraicNames;
    label voltageStateI;
    //- State of intracellular calcium (mM) under the model's own name,
    //  or -1 for a model without calcium
    label calciumStateI = -1;
    // Native time is ms/timeDivisor. Voltage is (mV + offsetMv)/spanMv.
    scalar timeDivisor = 1;
    scalar spanMv = 1;
    scalar offsetMv = 0;
    ionicModelIO::VmTransform vmTransform = nullptr;
    //- Constant holding the troponin capacity (mM) that the model's calcium
    //  balance multiplies by the troponin binding rate of a tension model,
    //  or -1 for a model without that switch
    label troponinCapacityI = -1;
    //- Second cytosolic calcium state of a model with two calcium regions,
    //  or -1. The calcium signal is then the volume average of the two.
    label calcium2StateI = -1;
    //- Constant holding the volume fraction of the calciumStateI region
    //  within the cytosol, for a model with two calcium regions
    label calcium1FractionI = -1;

    // Preserve the arithmetic order of each backend at the PDE boundary.
    scalar timeScale() const { return 1000/timeDivisor; }
    scalar modelTime(scalar seconds) const { return seconds*1000/timeDivisor; }
    scalar vmInputScale() const { return 1000/spanMv; }
    scalar vmInputOffset() const { return offsetMv/spanMv; }
    scalar prescribedVm(scalar volts) const { return (volts*1000 + offsetMv)/spanMv; }
    scalar voltageMv(const scalarField& state) const
    {
        return state[voltageStateI]*spanMv - offsetMv;
    }
};

} // End namespace Foam

#endif

// ************************************************************************* //
