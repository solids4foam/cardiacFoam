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
    The signals that cell models exchange, with their units, names and
    sets. A model, a caller or a provider supplies some of them.
\*---------------------------------------------------------------------------*/

#ifndef couplingSignal_H
#define couplingSignal_H

namespace Foam
{

//- Signals exchanged between cell models, and between a cell model and
//  the domain that drives it. Each has one unit across the code.
enum class CouplingSignal
{
    VM,                     //- Membrane potential (mV)
    CAI,                    //- Intracellular Ca concentration (mM)
    TROPONIN_BINDING_RATE,  //- Rate of the Ca-bound fraction of troponin,
                            //  positive when binding (1/ms)
    ACTIVE_TENSION,         //- Active tension (kPa)
    STRETCH,                //- Fibre stretch (-)
    STRETCH_RATE,           //- Rate of fibre stretch (1/ms)
    ACTIVATION_TIME         //- Activation time of the cell (ms), negative
                            //  when the cell is never activated
};

//- Number of coupling signals
constexpr int nCouplingSignals = int(CouplingSignal::ACTIVATION_TIME) + 1;

inline const char* couplingSignalName(const CouplingSignal s)
{
    static const char* const names[] =
    {
        "Vm", "Cai", "troponinBindingRate", "Ta", "stretch", "stretchRate",
        "activationTime"
    };
    static_assert
    (
        sizeof(names)/sizeof(names[0]) == nCouplingSignals,
        "one name per CouplingSignal"
    );
    return names[int(s)];
}

//- A set of coupling signals, one bit per signal
using couplingSignalSet = unsigned;

constexpr couplingSignalSet couplingSignalBit(const CouplingSignal s)
{
    return 1u << unsigned(s);
}

} // End namespace Foam

#endif

// ************************************************************************* //
