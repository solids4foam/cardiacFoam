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

#include "TTP06Batched.H"
#include "TTP06StateTables.H"
#include "TTP06_2006Batch.H"
#include "TTP06_2006Names.H"

namespace Foam
{
    const ionicModelFamilyInfo& TTP06FamilyInfo();
}
#include "addToRunTimeSelectionTable.H"
#include "ionicModelIO.H"
#include "Pstream.H"

#ifdef HAS_CUDA
namespace Foam
{
    void launchTTP06Device
    (
        batchedDeviceKernel kernel,
        const batchedDeviceArgs& args
    );
}
#endif

namespace Foam
{
    defineTypeNameAndDebug(TTP06Batched, 0);
    addToRunTimeSelectionTable
    (
        ionicModel,
        TTP06Batched,
        dictionary
    );
}

namespace Foam
{
    const ionicModelFamilyInfo& TTP06BatchedInfo()
    {
        static const ionicModelFamilyInfo info = []
        {
            ionicModelFamilyInfo i = TTP06FamilyInfo();
            i.nSupport = NUM_TTP06_BATCH_SUPPORT;
            i.IionSlot = TTP06_BATCH_SUPPORT_Iion_cm;
            i.setStateTables<TTP06StateTables>();
            i.initConsts =
                [](double* c, double* r, double* y, label tissue, label, const dictionary& dict)
                {
                    TTP06initConsts(c, r, y, tissue, dict);
                };
#ifdef HAS_CUDA
            i.deviceLauncher = launchTTP06Device;
#endif
            i.deviceVariants = batchedDeviceVariant::fusedEuler;
            return i;
        }();
        return info;
    }
}

Foam::TTP06Batched::TTP06Batched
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
        TTP06BatchedInfo()
    )
{
    initialise();
}

Foam::TTP06Batched::~TTP06Batched() = default;


Foam::List<Foam::word> Foam::TTP06Batched::supportedTissueTypes() const
{
    return {"endocardialCells", "mCells", "epicardialCells"};
}


void Foam::TTP06Batched::solveOnHost
(
    const scalar stepStartTime,
    const scalar deltaT,
    const scalarField& Vm,
    scalarField& Im
)
{
    solveODEImpl(*this, stepStartTime, deltaT, Vm, Im);
}


void Foam::TTP06Batched::reactionAdvance(const cellBatch& batch) const
{
    reactionAdvanceImpl(*this, batch);
}


Foam::scalar Foam::TTP06Batched::endReaction
(
    label i,
    const cellOdeInputs& input,
    const cellSignals& stage,
    unsigned exchanges
)
{
    return endReactionImpl(*this, i, input, stage, exchanges);
}


void Foam::TTP06Batched::evaluateState
(
    const scalar modelTime,
    const scalarUList& stateValues,
    scalarUList& rateValues,
    scalarUList& algebraicValues
) const
{
    TTP06computeVariables
    (
        modelTime,
        CONSTANTS_.data(),
        rateValues.data(),
        const_cast<scalarUList&>(stateValues).data(),
        algebraicValues.data(),
        solveVmWithinODESolver(),
        stimulusProtocol()
    );
}


void Foam::TTP06Batched::evaluateState
(
    const label cellI,
    const scalar modelTime,
    const scalarUList& stateValues,
    scalarUList& rateValues,
    scalarUList& algebraicValues
) const
{
    scalarField& cellConstants = constants(cellI);

    TTP06computeVariables
    (
        modelTime,
        cellConstants.data(),
        rateValues.data(),
        const_cast<scalarUList&>(stateValues).data(),
        algebraicValues.data(),
        solveVmWithinODESolver(),
        stimulusProtocol()
    );
}


void Foam::TTP06Batched::evaluateHotPathState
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
        [](auto&&... a) { TTP06ComputeVariablesBatch(a...); },
        cellI, modelTime, stateValues, rateValues, supportValues
    );
}


void Foam::TTP06Batched::evaluateHotPathWithSignals
(
    const label cellI,
    const scalar modelTime,
    const scalarUList& stateValues,
    scalarUList& rateValues,
    scalarUList& supportValues,
    const scalar* signals
) const
{
    evaluateHotPathKernel
    (
        [signals](auto&&... a)
        {
            TTP06ComputeVariablesBatch
            (
                a..., &signals[int(CouplingSignal::TROPONIN_BINDING_RATE)]
            );
        },
        cellI, modelTime, stateValues, rateValues, supportValues
    );
}


void Foam::TTP06Batched::derivatives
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
