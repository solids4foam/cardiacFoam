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

#include "TNNPBatched.H"
#include "TNNPStateTables.H"
#include "TNNP_2004Batch.H"
#include "TNNP_2004Names.H"

namespace Foam
{
    const ionicModelFamilyInfo& TNNPFamilyInfo();
}
#include "addToRunTimeSelectionTable.H"
#include "ionicModelIO.H"
#include "Pstream.H"

#ifdef HAS_CUDA
namespace Foam
{
    void launchTNNPDevice
    (
        batchedDeviceKernel kernel,
        const batchedDeviceArgs& args
    );
}
#endif

namespace Foam
{
    defineTypeNameAndDebug(TNNPBatched, 0);
    addToRunTimeSelectionTable
    (
        ionicModel,
        TNNPBatched,
        dictionary
    );
}

namespace Foam
{
    const ionicModelFamilyInfo& TNNPBatchedInfo()
    {
        static const ionicModelFamilyInfo info = []
        {
            ionicModelFamilyInfo i = TNNPFamilyInfo();
            i.nSupport = NUM_TNNP_BATCH_SUPPORT;
            i.IionSlot = TNNP_BATCH_SUPPORT_Iion_cm;
            i.setStateTables<TNNPStateTables>();
            i.initConsts =
                [](double* c, double* r, double* y, label tissue, label, const dictionary& dict)
                {
                    TNNPinitConsts(c, r, y, tissue, dict);
                };
#ifdef HAS_CUDA
            i.deviceLauncher = launchTNNPDevice;
#endif
            i.deviceVariants =
                batchedDeviceVariant::fusedEuler
              | batchedDeviceVariant::reuseVoltageGateSupport;
            return i;
        }();
        return info;
    }
}

Foam::TNNPBatched::TNNPBatched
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
        TNNPBatchedInfo()
    )
{
    initialise();
}

Foam::TNNPBatched::~TNNPBatched() = default;


Foam::List<Foam::word> Foam::TNNPBatched::supportedTissueTypes() const
{
    return {"endocardialCells", "mCells", "epicardialCells"};
}


void Foam::TNNPBatched::solveOnHost
(
    const scalar stepStartTime,
    const scalar deltaT,
    const scalarField& Vm,
    scalarField& Im
)
{
    solveODEImpl(*this, stepStartTime, deltaT, Vm, Im);
}


void Foam::TNNPBatched::reactionAdvance(const cellBatch& batch) const
{
    reactionAdvanceImpl(*this, batch);
}


Foam::scalar Foam::TNNPBatched::endReaction
(
    label i,
    const cellOdeInputs& input,
    const cellSignals& stage,
    unsigned exchanges
)
{
    return endReactionImpl(*this, i, input, stage, exchanges);
}


void Foam::TNNPBatched::evaluateState
(
    const scalar modelTime,
    const scalarUList& stateValues,
    scalarUList& rateValues,
    scalarUList& algebraicValues
) const
{
    TNNPcomputeRates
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


void Foam::TNNPBatched::evaluateState
(
    const label cellI,
    const scalar modelTime,
    const scalarUList& stateValues,
    scalarUList& rateValues,
    scalarUList& algebraicValues
) const
{
    scalarField& cellConstants = constants(cellI);

    TNNPcomputeRates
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


void Foam::TNNPBatched::evaluateHotPathState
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
        [](auto&&... a) { TNNPComputeVariablesBatch(a...); },
        cellI, modelTime, stateValues, rateValues, supportValues
    );
}


void Foam::TNNPBatched::evaluateHotPathWithSignals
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
            TNNPComputeVariablesBatch
            (
                a..., &signals[int(CouplingSignal::TROPONIN_BINDING_RATE)]
            );
        },
        cellI, modelTime, stateValues, rateValues, supportValues
    );
}


void Foam::TNNPBatched::derivatives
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
