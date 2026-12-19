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
    CAI_REGION_1,           //- Ca concentration of the first cytosolic
                            //  region of a two-region model (mM)
    CAI_REGION_2,           //- Ca concentration of its second region (mM)
    REGION_1_FRACTION,      //- Volume fraction of the first region (-)
    TROPONIN_BINDING_RATE_REGION_1, //- Troponin binding rate in the first
                                    //  region (1/ms)
    TROPONIN_BINDING_RATE_REGION_2  //- Troponin binding rate in the second
                                    //  region (1/ms)
};

//- Number of coupling signals
constexpr int nCouplingSignals =
    int(CouplingSignal::TROPONIN_BINDING_RATE_REGION_2) + 1;

inline const char* couplingSignalName(const CouplingSignal s)
{
    static const char* const names[] =
    {
        "Vm", "Cai", "troponinBindingRate", "Ta", "stretch", "stretchRate",
        "CaiRegion1", "CaiRegion2", "region1Fraction",
        "troponinBindingRateRegion1", "troponinBindingRateRegion2"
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

//- The troponin binding rates: of a one-region model, or of each region
constexpr couplingSignalSet troponinBindingRates =
    couplingSignalBit(CouplingSignal::TROPONIN_BINDING_RATE)
  | couplingSignalBit(CouplingSignal::TROPONIN_BINDING_RATE_REGION_1)
  | couplingSignalBit(CouplingSignal::TROPONIN_BINDING_RATE_REGION_2);

//- The calcium signals of a model with two cytosolic regions
constexpr couplingSignalSet calciumRegionSignals =
    couplingSignalBit(CouplingSignal::CAI_REGION_1)
  | couplingSignalBit(CouplingSignal::CAI_REGION_2)
  | couplingSignalBit(CouplingSignal::REGION_1_FRACTION);

} // End namespace Foam

#endif

// ************************************************************************* //
