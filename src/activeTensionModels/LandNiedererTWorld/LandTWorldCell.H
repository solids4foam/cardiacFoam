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

#ifndef LandTWorldCell_H
#define LandTWorldCell_H

#include "cellOdeModel.H"
#include "landStretchRate.H"

namespace Foam
{

class LandTWorldCell : public cellOdeModel
{
    virtual scalar tensionInitial(label, label) const = 0;
    virtual scalarField& tensionConstants() const = 0;

protected:
    //- Largest stretch rate passed to the model (1/ms)
    virtual scalar stretchRateLimit() const { return 0.02; }
    scalar limitedStretchRate(const cellSignals& stage) const
    {
        const scalar limit = stretchRateLimit();
        return limitStretchRate(stage[CouplingSignal::STRETCH_RATE], limit);
    }

public:
    label cellSize(unsigned) const override;
    unsigned rateSignals() const override
    {
        return couplingSignalBit(CouplingSignal::TROPONIN_BINDING_RATE)
             | couplingSignalBit(CouplingSignal::ACTIVE_TENSION);
    }
    couplingSignalSet requiredSignals(unsigned) const override
    {
        return couplingSignalBit(CouplingSignal::CAI)
             | couplingSignalBit(CouplingSignal::STRETCH)
             | couplingSignalBit(CouplingSignal::STRETCH_RATE);
    }
    void initialiseCell(label, scalar*, unsigned) const override;
    void cellRates
    (
        label, scalar, const scalar*, scalar*,
        const cellOdeInputs&, cellSignals&, unsigned, cellGate*
    ) const override;
};

}
#endif
