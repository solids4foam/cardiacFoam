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

#include "TWorldBatched.H"
#include "TWorldStateTables.H"
#include "TWorld_2025Batch.H"
#include "TWorld_2025.H"
#include "batchedRushLarsenEntry.H"

namespace Foam
{
    const ionicModelFamilyInfo& TWorldFamilyInfo();
}

#include "addToRunTimeSelectionTable.H"
#include "ionicModelIO.H"
#include "stimulusIO.H"
#include "Pstream.H"

#ifdef HAS_CUDA
namespace Foam
{
    void launchTWorldDevice
    (
        batchedDeviceKernel kernel,
        const batchedDeviceArgs& args
    );
}
#endif

namespace Foam
{
    const ionicModelFamilyInfo& TWorldBatchedInfo()
    {
        static const ionicModelFamilyInfo info = []
        {
            ionicModelFamilyInfo i = TWorldFamilyInfo();
            i.nSupport = NUM_TWORLD_BATCH_SUPPORT;
            i.IionSlot = TWORLD_BATCH_SUPPORT_Iion_cm;
            i.setStateTables<TWorldStateTables>();
            i.initConsts =
                [](double* c, double* r, double* y, label tissue, label sex, const dictionary& dict)
                {
                    TWorldinitConsts(c, r, y, tissue, sex, dict);
                };
#ifdef HAS_CUDA
            i.deviceLauncher = launchTWorldDevice;
#endif
            i.deviceVariants =
                batchedDeviceVariant::fusedEuler
              | batchedDeviceVariant::fusedRushLarsenOnRequest
              | batchedDeviceVariant::reuseVoltageGateSupport;
            return i;
        }();
        return info;
    }
}


void Foam::TWorldBatched::publishBatch(const cellBatch& batch) const
{
    reactionVoltage(batch);
    for (label k=0; k<batch.count; ++k)
    {
        batch.signals[k][CouplingSignal::CAI] = state(batch.point(k), cai);
        batch.signals[k][CouplingSignal::VM] = state(batch.point(k), v);
    }
}

void Foam::TWorldBatched::batchRates(const cellBatch&) const
{}

void Foam::TWorldBatched::advanceBatch
(
    const cellBatch& batch, scalar, cellOdeMethods::method
) const
{
    reactionAdvance(batch);
}

bool Foam::TWorldBatched::supports
(
    cellOdeMethods::method m, unsigned exchanges
) const
{
    return m != cellOdeMethods::rushLarsen2 || !requiredSignals(exchanges);
}


namespace Foam
{
    defineTypeNameAndDebug(TWorldBatched, 0);
    addToRunTimeSelectionTable
    (
        ionicModel,
        TWorldBatched,
        dictionary
    );
}


Foam::TWorldBatched::TWorldBatched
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
        TWorldBatchedInfo()
    )
{
    initialise();
}


Foam::TWorldBatched::~TWorldBatched() = default;


void Foam::TWorldBatched::solveOnHost
(
    const scalar stepStartTime,
    const scalar deltaT,
    const scalarField& Vm,
    scalarField& Im
)
{
    solveODEImpl(*this, stepStartTime, deltaT, Vm, Im);
}


void Foam::TWorldBatched::reactionAdvance(const cellBatch& batch) const
{
    reactionAdvanceImpl(*this, batch);
}


Foam::scalar Foam::TWorldBatched::endReaction
(
    label i,
    const cellOdeInputs& input,
    const cellSignals& stage,
    unsigned exchanges
)
{
    return endReactionImpl(*this, i, input, stage, exchanges);
}


Foam::List<Foam::word> Foam::TWorldBatched::supportedTissueTypes() const
{
    return {"epicardialCells", "mCells", "endocardialCells"};
}

Foam::List<Foam::word> Foam::TWorldBatched::supportedSexTypes() const
{
    return {"neutral", "male", "female"};
}


Foam::scalarField Foam::TWorldBatched::initialStatesForTissue
(
    const label tissueFlag
) const
{
    return tissueStates(tissueFlag, sex(), dict());
}


void Foam::TWorldBatched::evaluateState
(
    const scalar modelTime,
    const scalarUList& stateValues,
    scalarUList& rateValues,
    scalarUList& algebraicValues
) const
{
    TWorldcomputeVariables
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


void Foam::TWorldBatched::evaluateState
(
    const label cellI,
    const scalar modelTime,
    const scalarUList& stateValues,
    scalarUList& rateValues,
    scalarUList& algebraicValues
) const
{
    scalarField& cellConstants = constants(cellI);

    TWorldcomputeVariables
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


void Foam::TWorldBatched::evaluateHotPathState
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
        [](auto&&... a) { TWorldComputeVariablesBatch(a..., nullptr); },
        cellI, modelTime, stateValues, rateValues, supportValues
    );
}


void Foam::TWorldBatched::evaluateHotPathStateWithSignals
(
    const label cellI,
    const scalar modelTime,
    const scalarUList& stateValues,
    scalarUList& rateValues,
    scalarUList& supportValues,
    const cellSignals& lane,
    const unsigned exchanges
) const
{
    const scalar* bindingRate =
        requiredSignals(exchanges)
      ? &lane.value[int(CouplingSignal::TROPONIN_BINDING_RATE)]
      : nullptr;
    evaluateHotPathKernel
    (
        [bindingRate](auto&&... a)
        {
            TWorldComputeVariablesBatch(a..., bindingRate);
        },
        cellI, modelTime, stateValues, rateValues, supportValues
    );
}


void Foam::TWorldBatched::derivatives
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

void Foam::TWorldBatched::prepareReaction(label i, scalar volts, cellOdeInputs& input)
{
    input.prescribedVoltage = !solveVmWithinODESolver();
    input.useProtocol = !input.prescribedVoltage;
    // On fixed steps the voltage is set by beginReaction
    if (input.prescribedVoltage && adaptiveReaction())
    {
        state(i, v) = vmToState(volts);
    }
}

Foam::scalar Foam::TWorldBatched::reactionCurrent
(
    label i, scalar t, const cellSignals& stage, unsigned exchanges
)
{
    scalar y[NUM_STATES], rates[NUM_STATES] = {}, a[NUM_ALGEBRAIC] = {};
    for (label j=0; j<NUM_STATES; ++j) y[j] = state(i, j);
    ::TWorldcomputeVariables
    (
        t, constants(i).data(), rates, y, a, solveVmWithinODESolver(),
        stimulusProtocol(), &y[contraction_Ca_TRPN],
        requiredSignals(exchanges) ? &stage.value[int(CouplingSignal::TROPONIN_BINDING_RATE)] : nullptr
    );
    for (label j=0; j<NUM_STATES; ++j) rate(i, j) = rates[j];
    if (persistentAlgebraicsEnabled())
        for (label j=0; j<NUM_ALGEBRAIC; ++j) algebraic(i, j) = a[j];
    setIOEvaluationModelTime(t);
    markIODirty();
    return a[Iion_cm];
}

