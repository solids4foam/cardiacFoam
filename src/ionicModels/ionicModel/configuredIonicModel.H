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

Class
    Foam::configuredIonicModel

Description
    Shared heterogeneity configuration layer for non-batched scalar ionic
    models. Stores per-integration-point heterogeneous constants and
    forwards heterogeneity setup to ionicHeterogeneityOrchestrator.

Author
    Simao Nieto de Castro, UCD.
\*---------------------------------------------------------------------------*/

#ifndef configuredIonicModel_H
#define configuredIonicModel_H

#include "ionicModel.H"
#include "ionicModelFamilyInfo.H"
#include "ionicReactionBlock.H"
#include "ionicHeterogeneityOrchestrator.H"
#include "restartStateIO.H"

#include <fstream>

namespace Foam
{

/*---------------------------------------------------------------------------*\
                    Class configuredIonicModel Declaration
\*---------------------------------------------------------------------------*/

class configuredIonicModel
:
    public ionicModel
{
    friend class ionicSignalBlock<configuredIonicModel>;
    friend class ionicReactionBlock<configuredIonicModel>;
    ionicReactionBlock<configuredIonicModel> reaction_{*this};

    void trialRates
    (
        label i, scalar t, const scalar* y, scalar* r, const scalar* signals
    ) const
    {
        nativeRates(i, t, y, r, signals);
    }
    scalar& nativeState(label i, label j) { return STATES_[i][j]; }

protected:
    mutable PtrList<scalarField> STATES_;

    virtual const ionicModelFamilyInfo& familyInfo() const = 0;

    //- Rates of point i at native time t. signals holds the values of the
    //  cell system's signals (indexed by CouplingSignal) when the case
    //  selects one of the family's takesSignals, else it is null.
    virtual void nativeRates
    (
        label i, scalar t, const scalar* y, scalar* rates,
        const scalar* signals
    ) const = 0;

    //- Algebraics and rates of point i at the end of an interval; returns
    //  the ionic current. signals as for nativeRates.
    virtual scalar finishPoint(label i, scalar tEnd, const scalar* signals) = 0;

private:
    label activeIntegrationPoint_ = 0;

protected:

    //- Per-integration-point constants when transmural/named-region/
    //  cellZone or apex-base heterogeneity is configured
    mutable PtrList<scalarField> HETEROGENEOUS_CONSTANTS_;

public:
    label calciumStateIndex() const override
    {
        return familyInfo().calciumStateI;
    }
    scalar protocolTimeUnit() const override
    {
        return familyInfo().timeDivisor;
    }
    const cellOdeModel* cellOde() const override { return &reaction_; }
    void prepareReaction(label i, scalar volts, cellOdeInputs& input) override
    {
        reaction_.prepare(i, volts, input);
    }
    cellStateView cellStorage(unsigned) override
    {
        cellStateView view;
        view.width = familyInfo().nStates;
        view.points = STATES_.size();
        view.rows = &STATES_;
        return view;
    }
    scalar reactionCurrent
    (
        label i, scalar t, const cellSignals& stage, unsigned exchanges
    ) override
    {
        return finishPoint
        (
            i, t/familyInfo().timeDivisor, reaction_.signals(stage, exchanges)
        );
    }


    configuredIonicModel
    (
        const dictionary& dict, label count, scalar dt, Switch internalVm = false
    )
    :
        ionicModel(dict, count, dt, internalVm),
        STATES_(count)
    {}

    const PtrList<scalarField>* ioStatesPtr() const override { return &STATES_; }

    ionicModelIO::VmTransform ioVmTransform() const override
    {
        return familyInfo().vmTransform;
    }

    void solveODE(scalar, scalar, const scalarField&, scalarField&) override;
    void derivatives(scalar, const scalarField&, scalarField&) const override;

    virtual bool supportsRestartState() const override
    {
        return ioStatesPtr() != nullptr;
    }

    virtual bool readRestartState(const fvMesh& mesh) override
    {
        PtrList<scalarField>* states =
            const_cast<PtrList<scalarField>*>(ioStatesPtr());
        if (states == nullptr || states->empty())
        {
            return false;
        }

        return restartStateIO::readStates
        (
            mesh,
            type(),
            restartStateName(),
            ioNumStates(),
            *states,
            restartStateBlock()
        );
    }

    virtual void writeRestartState(const fvMesh& mesh) const override
    {
        const PtrList<scalarField>* states = ioStatesPtr();
        const PtrList<scalarField> noStates;

        // A processor without rows still takes part in a global write
        if
        (
            (states == nullptr || states->empty())
         && !restartStateBlock().global
        )
        {
            return;
        }

        restartStateIO::writeStates
        (
            mesh,
            type(),
            restartStateName(),
            ioNumStates(),
            states ? *states : noStates,
            restartStateBlock()
        );
    }

    virtual void refreshRestartState
    (
        const scalar t,
        const scalarField& Vm
    ) override
    {
        scalarField Im(Vm.size(), 0.0);
        evaluateIonicCurrent(t, Vm, Im);
    }

    virtual void configureIonicHeterogeneity
    (
        const scalarField& transmuralDistance,
        const dictionary& heterogeneityDict
    ) override
    {
        ionicHeterogeneityOrchestrator::configureRegionHeterogeneity
        (
            *this, transmuralDistance, heterogeneityDict, HETEROGENEOUS_CONSTANTS_
        );
    }

    virtual void configureGradientAxisHeterogeneity
    (
        const scalarField& fieldValues,
        const dictionary& dict
    ) override
    {
        ionicHeterogeneityOrchestrator::configureGradientAxisHeterogeneity
        (
            *this, fieldValues, dict, HETEROGENEOUS_CONSTANTS_
        );
    }
};

} // End namespace Foam

#endif

// ************************************************************************* //
