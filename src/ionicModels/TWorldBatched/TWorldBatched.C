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
#include <array>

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
namespace
{
    //- Gate entry of each state, for the code without a model instance
    const batchedRushLarsenEntry& TWorldGateOfState(const label stateI)
    {
        static const std::array<batchedRushLarsenEntry, NUM_STATES> byState = []
        {
            std::array<batchedRushLarsenEntry, NUM_STATES> t{};
            t.fill(rlNone());
            for (const ionicGate& g : TWorldGates) t[g.state] = g.entry;
            return t;
        }();
        return byState[stateI];
    }
}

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
    for (label k=0; k<batch.count; ++k)
    {
        batch.signals[k][CouplingSignal::CAI] = state(batch.point(k), cai);
        batch.signals[k][CouplingSignal::VM] = state(batch.point(k), v);
    }
}

void Foam::TWorldBatched::batchRates(const cellBatch& batch) const
{
    if (batch.view->pointMap)
    {
        FatalErrorInFunction
            << "TWorldBatched evaluates contiguous native ranges only"
            << exit(FatalError);
    }
    const bool feedback = requiredSignals(batch.exchanges);
    if (feedback)
    {
        if (bindingRates_.size() < batch.count) bindingRates_.setSize(batch.count);
        for (label k=0; k<batch.count; ++k)
            bindingRates_[k] = batch.signals[k][CouplingSignal::TROPONIN_BINDING_RATE];
    }
    const auto pulse = stimulusIO::toPOD(stimulusProtocol());
    // Each run shares a pulse status. The native kernel retains the
    // population stride even when the range covers a partial batch.
    for (label begin=0; begin<batch.count;)
    {
        const auto& input = batch.inputs[begin];
        label end = begin+1;
        while
        (
            end < batch.count && !hasHeterogeneousConstants()
         && batch.inputs[end].stimulated == input.stimulated
         && batch.inputs[end].useProtocol == input.useProtocol
         && batch.inputs[end].prescribedVoltage == input.prescribedVoltage
        ) ++end;
        TWorldComputeVariablesBatch
        (
            (input.useProtocol || input.prescribedVoltage)
          ? batch.time
          : stimulusIO::localPulseTime(stimulusProtocol(), input.stimulated),
            constants(batch.first+begin).cdata(),
            nCells(), batch.first+begin, batch.first+end,
            statesSoAData(), ratesSoAData(), supportSoAData(), !input.prescribedVoltage,
            pulse,
            feedback ? bindingRates_.cdata()+begin : nullptr
        );
        if (input.prescribedVoltage)
            for (label k=begin; k<end; ++k)
                rate(batch.first+k, v) = batch.inputs[k].voltageRate;
        begin = end;
    }
    if (batch.gates)
    {
        scalar supportValues[NUM_TWORLD_BATCH_SUPPORT];
        for (label k=0; k<batch.count; ++k)
        {
            for (label s=0; s<NUM_TWORLD_BATCH_SUPPORT; ++s)
                supportValues[s] = supportSoAData()[s*nCells()+batch.first+k];
            for (label j=0; j<cellSize(batch.exchanges); ++j)
            {
                auto& gate = batch.gates[j*batch.count+k];
                if
                (
                    (j == v && batch.inputs[k].prescribedVoltage)
                 || !resolveSupportRushLarsenEntry
                    (
                        TWorldGateOfState(j), constants(batch.first+k).cdata(),
                        supportValues, VSMALL, gate.steady, gate.tau
                    )
                )
                    gate = {};
            }
        }
    }
}

// The assembled ionic block uses the native dispatch table, including
// the same Euler fallback for states without valid gate coefficients.
void Foam::TWorldCell::gateCoefficients
(
    label size, const scalar* constants, const scalar* algebraic, cellGate* gates
)
{
    scalar support[NUM_TWORLD_BATCH_SUPPORT] = {};
    for (label i=0; i<size; ++i)
    {
        const auto& entry = TWorldGateOfState(i);
        projectScalarRushLarsenEntryToSupport(entry, constants, algebraic, support);
        if (!resolveSupportRushLarsenEntry
            (entry, constants, support, VSMALL, gates[i].steady, gates[i].tau))
        {
            gates[i].tau = 0;
        }
    }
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


namespace
{
    //- Write the fast-state self-derivatives into the hot-path support
    void writeTWorldFastStateDerivatives
    (
        const double* constants,
        const Foam::scalarUList& stateValues,
        const Foam::scalarField& algebraics,
        Foam::scalarUList& supportValues
    )
    {
        using namespace Foam;

        const TWorldFastStateDerivatives dfdy =
            TWorldFastStateSelfDerivatives
            (
                constants,
                stateValues[cai],
                stateValues[casr],
                stateValues[caj],
                stateValues[buffers_Csqn],
                stateValues[buffers_SLLj],
                stateValues[buffers_SLHj],
                stateValues[buffers_SLLsl],
                stateValues[buffers_SLHsl],
                stateValues[ryr_O],
                stateValues[ryr_O_p],
                stateValues[camk_f_RyR],
                algebraics[AV_Vmax_mult],
                algebraics[AV_phosphorylationTotal],
                TWorldIKrRates
                {
                    algebraics[AV_IKr_alpha],
                    algebraics[AV_IKr_beta],
                    algebraics[AV_alpha_2],
                    algebraics[AV_beta_2],
                    algebraics[AV_alpha_i],
                    algebraics[AV_beta_i],
                    algebraics[AV_alpha_C2ToI],
                    algebraics[AV_beta_ItoC2]
                }
            );

        supportValues[TWORLD_BATCH_SUPPORT_dfdy_caj] = dfdy.caj;
        supportValues[TWORLD_BATCH_SUPPORT_dfdy_casl] = dfdy.casl;
        supportValues[TWORLD_BATCH_SUPPORT_dfdy_casr] = dfdy.casr;
        supportValues[TWORLD_BATCH_SUPPORT_dfdy_buffers_Csqn] = dfdy.buffers_Csqn;
        supportValues[TWORLD_BATCH_SUPPORT_dfdy_C0] = dfdy.C0;
        supportValues[TWORLD_BATCH_SUPPORT_dfdy_C1] = dfdy.C1;
        supportValues[TWORLD_BATCH_SUPPORT_dfdy_C2] = dfdy.C2;
        supportValues[TWORLD_BATCH_SUPPORT_dfdy_O] = dfdy.O;
        supportValues[TWORLD_BATCH_SUPPORT_dfdy_I] = dfdy.I;
        supportValues[TWORLD_BATCH_SUPPORT_dfdy_casr_buffers_Csqn] =
            dfdy.casr_buffers_Csqn;
        supportValues[TWORLD_BATCH_SUPPORT_dfdy_buffers_Csqn_casr] =
            dfdy.buffers_Csqn_casr;
    }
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
    scalarField& cellConstants = constants(cellI);
    scalarField algebraics(NUM_ALGEBRAIC, 0.0);
    evaluateState(cellI, modelTime, stateValues, rateValues, algebraics);

    projectGatesToSupport(cellConstants, algebraics, supportValues);
    supportValues[Foam::TWORLD_BATCH_SUPPORT_Iion_cm] = algebraics[Iion_cm];
    writeTWorldFastStateDerivatives
    (
        cellConstants.cdata(),
        stateValues,
        algebraics,
        supportValues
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
    if (input.prescribedVoltage)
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

