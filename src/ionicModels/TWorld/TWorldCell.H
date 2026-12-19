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

#ifndef TWorldCell_H
#define TWorldCell_H

#include "cellOdeModel.H"
#include "stimulusIO.H"

namespace Foam
{

// Both storage backends expose the same compact ionic block. Only the
// native buffer occupancy survives when no binding rate is returned.
class TWorldCell : public cellOdeModel
{
    virtual scalar ionicInitial(label, label) const = 0;
    virtual scalarField& ionicConstants(label) const = 0;
    virtual const StimulusProtocol& cellPulse() const = 0;

    static void gateCoefficients
    (
        label size, const scalar* constants, const scalar* algebraic, cellGate* gates
    );

protected:
    static scalarField tissueStates(label tissue, label sex, const dictionary& dict);

public:
    bool hasGates() const override { return true; }
    label cellSize(unsigned exchanges) const override;
    unsigned stateSignals() const override
    {
        return couplingSignalBit(CouplingSignal::VM) | couplingSignalBit(CouplingSignal::CAI);
    }
    unsigned requiredSignals(unsigned exchanges) const override
    {
        return exchanges & couplingSignalBit(CouplingSignal::TROPONIN_BINDING_RATE);
    }
    void initialiseCell(label, scalar*, unsigned) const override;
    void publishCell(label, const scalar*, cellSignals&) const override;
    void cellRates
    (
        label, scalar, const scalar*, scalar*,
        const cellOdeInputs&, cellSignals&, unsigned, cellGate*
    ) const override;
};

}
#endif
