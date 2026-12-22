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

#include "TrovatoBatched.H"
#include "TrovatoStateTables.H"
#include "Trovato_2020Batch.H"
#include <cmath>

namespace Foam
{
    const ionicModelFamilyInfo& TrovatoFamilyInfo();
}


#include "addToRunTimeSelectionTable.H"
#include "Pstream.H"

#ifdef HAS_CUDA
namespace Foam
{
    void launchTrovatoDevice
    (
        batchedDeviceKernel kernel,
        const batchedDeviceArgs& args
    );
}
#endif

namespace Foam
{
    defineTypeNameAndDebug(TrovatoBatched, 0);
    addToRunTimeSelectionTable
    (
        ionicModel,
        TrovatoBatched,
        dictionary
    );
}

namespace Foam
{
    const ionicModelFamilyInfo& TrovatoBatchedInfo()
    {
        static const ionicModelFamilyInfo info = []
        {
            ionicModelFamilyInfo i = TrovatoFamilyInfo();
            i.nSupport = NUM_TROVATO_BATCH_SUPPORT;
            i.IionSlot = TROVATO_BATCH_SUPPORT_Iion_cm;
            i.setStateTables<TrovatoStateTables>();
            i.initConsts =
                [](double* c, double* r, double* y, label tissue, label, const dictionary& dict)
                {
                    TrovatoinitConsts(c, r, y, tissue, dict);
                };
#ifdef HAS_CUDA
            i.deviceLauncher = launchTrovatoDevice;
#endif
            i.deviceVariants = batchedDeviceVariant::reuseVoltageGateSupport;
            return i;
        }();
        return info;
    }
}

Foam::TrovatoBatched::TrovatoBatched
(
    const dictionary& dict,
    const label num,
    const scalar initialDeltaT,
    const Switch solveVmWithinODESolver
)
:
    configuredBatchedIonicModel
    (
        dict,
        num,
        initialDeltaT,
        solveVmWithinODESolver,
        NUM_STATES,
        NUM_ALGEBRAIC,
        TrovatoBatchedInfo()
    )
{
    initialise();
}

Foam::TrovatoBatched::~TrovatoBatched() = default;


Foam::List<Foam::word> Foam::TrovatoBatched::supportedTissueTypes() const
{
    return {"myocyte"};
}


void Foam::TrovatoBatched::evaluateState
(
    const scalar modelTime,
    const scalarUList& stateValues,
    scalarUList& rateValues,
    scalarUList& algebraicValues
) const
{
    TrovatocomputeVariables
    (
        modelTime,
        CONSTANTS_.data(),
        rateValues.data(),
        const_cast<scalarUList&>(stateValues).data(),
        algebraicValues.data(),
        tissue(),
        solveVmWithinODESolver(),
        stimulusProtocol()
    );
}


void Foam::TrovatoBatched::evaluateState
(
    const label cellI,
    const scalar modelTime,
    const scalarUList& stateValues,
    scalarUList& rateValues,
    scalarUList& algebraicValues
) const
{
    scalarField& cellConstants = constants(cellI);
    TrovatocomputeVariables
    (
        modelTime,
        cellConstants.data(),
        rateValues.data(),
        const_cast<scalarUList&>(stateValues).data(),
        algebraicValues.data(),
        tissue(),
        solveVmWithinODESolver(),
        stimulusProtocol()
    );
}


void Foam::TrovatoBatched::evaluateHotPathState
(
    const label cellI,
    const scalar modelTime,
    const scalarUList& stateValues,
    scalarUList& rateValues,
    scalarUList& supportValues
) const
{
    evaluateHotPathKernel
    (
        [](auto&&... a) { TrovatoComputeVariablesBatch(a...); },
        cellI, modelTime, stateValues, rateValues, supportValues
    );
}


void Foam::TrovatoBatched::solveOnHost
(
    const scalar stepStartTime,
    const scalar deltaT,
    const scalarField& Vm,
    scalarField& Im
)
{
    solveODEImpl(*this, stepStartTime, deltaT, Vm, Im);
}


void Foam::TrovatoBatched::reactionAdvance(const cellBatch& batch) const
{
    reactionAdvanceImpl(*this, batch);
}


Foam::scalar Foam::TrovatoBatched::endReaction
(
    label i,
    const cellOdeInputs& input,
    const cellSignals& stage,
    unsigned exchanges
)
{
    return endReactionImpl(*this, i, input, stage, exchanges);
}


void Foam::TrovatoBatched::derivatives
(
    const scalar t,
    const scalarField& y,
    scalarField& dydt
) const
{
    scalarField algebraics(NUM_ALGEBRAIC, 0.0);
    evaluateState(t, y, dydt, algebraics);
}

// ************************************************************************* //
