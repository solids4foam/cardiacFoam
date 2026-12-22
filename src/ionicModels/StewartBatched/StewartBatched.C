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

#include "StewartBatched.H"
#include "StewartStateTables.H"
#include "Stewart_2009Batch.H"
#include <cmath>

namespace Foam
{
    const ionicModelFamilyInfo& StewartFamilyInfo();
}


#include "addToRunTimeSelectionTable.H"
#include "Pstream.H"

#ifdef HAS_CUDA
namespace Foam
{
    void launchStewartDevice
    (
        batchedDeviceKernel kernel,
        const batchedDeviceArgs& args
    );
}
#endif

namespace Foam
{
    defineTypeNameAndDebug(StewartBatched, 0);
    addToRunTimeSelectionTable
    (
        ionicModel,
        StewartBatched,
        dictionary
    );
}

namespace Foam
{
    const ionicModelFamilyInfo& StewartBatchedInfo()
    {
        static const ionicModelFamilyInfo info = []
        {
            ionicModelFamilyInfo i = StewartFamilyInfo();
            i.nSupport = NUM_STEWART_BATCH_SUPPORT;
            i.IionSlot = STEWART_BATCH_SUPPORT_Iion_cm;
            i.setStateTables<StewartStateTables>();
            i.initConsts =
                [](double* c, double* r, double* y, label tissue, label, const dictionary& dict)
                {
                    StewartinitConsts(c, r, y, tissue, dict);
                };
#ifdef HAS_CUDA
            i.deviceLauncher = launchStewartDevice;
#endif
            i.deviceVariants = batchedDeviceVariant::reuseVoltageGateSupport;
            return i;
        }();
        return info;
    }
}

Foam::StewartBatched::StewartBatched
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
        StewartBatchedInfo()
    )
{
    initialise();
}

Foam::StewartBatched::~StewartBatched() = default;


Foam::List<Foam::word> Foam::StewartBatched::supportedTissueTypes() const
{
    return {"myocyte"};
}


void Foam::StewartBatched::evaluateState
(
    const scalar modelTime,
    const scalarUList& stateValues,
    scalarUList& rateValues,
    scalarUList& algebraicValues
) const
{
    StewartcomputeVariables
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


void Foam::StewartBatched::evaluateState
(
    const label cellI,
    const scalar modelTime,
    const scalarUList& stateValues,
    scalarUList& rateValues,
    scalarUList& algebraicValues
) const
{
    scalarField& cellConstants = constants(cellI);
    StewartcomputeVariables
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


void Foam::StewartBatched::evaluateHotPathState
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
        [](auto&&... a) { StewartComputeVariablesBatch(a...); },
        cellI, modelTime, stateValues, rateValues, supportValues
    );
}


void Foam::StewartBatched::solveOnHost
(
    const scalar stepStartTime,
    const scalar deltaT,
    const scalarField& Vm,
    scalarField& Im
)
{
    solveODEImpl(*this, stepStartTime, deltaT, Vm, Im);
}


void Foam::StewartBatched::reactionAdvance(const cellBatch& batch) const
{
    reactionAdvanceImpl(*this, batch);
}


Foam::scalar Foam::StewartBatched::endReaction
(
    label i,
    const cellOdeInputs& input,
    const cellSignals& stage,
    unsigned exchanges
)
{
    return endReactionImpl(*this, i, input, stage, exchanges);
}


void Foam::StewartBatched::derivatives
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
