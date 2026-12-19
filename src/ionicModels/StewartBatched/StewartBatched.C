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
#include "Stewart_2009Batch.H"
#include "batchedRushLarsenEntry.H"
#include <array>
#include <cmath>

namespace Foam
{
    const ionicModelFamilyInfo& StewartFamilyInfo();
}

namespace
{
    const std::array<Foam::batchedRushLarsenEntry, NUM_STATES>
    StewartRushLarsenDispatch = []()
    {
        std::array<Foam::batchedRushLarsenEntry, NUM_STATES> t{};
        t.fill(Foam::rlNone());

        t[Ihyperpolarization_activated_current_y_gate_y]          = Foam::rlScalarAlgAndSupport(AV_tau_y,     AV_y_inf,     Foam::STEWART_BATCH_SUPPORT_tau_y,     Foam::STEWART_BATCH_SUPPORT_gInf_y);
        t[Irapid_time_dependent_potassium_current_Xr1_gate_Xr1]   = Foam::rlScalarAlgAndSupport(AV_tau_xr1,   AV_xr1_inf,   Foam::STEWART_BATCH_SUPPORT_tau_xr1,   Foam::STEWART_BATCH_SUPPORT_gInf_xr1);
        t[Irapid_time_dependent_potassium_current_Xr2_gate_Xr2]   = Foam::rlScalarAlgAndSupport(AV_tau_xr2,   AV_xr2_inf,   Foam::STEWART_BATCH_SUPPORT_tau_xr2,   Foam::STEWART_BATCH_SUPPORT_gInf_xr2);
        t[Islow_time_dependent_potassium_current_Xs_gate_Xs]      = Foam::rlScalarAlgAndSupport(AV_tau_xs,    AV_xs_inf,    Foam::STEWART_BATCH_SUPPORT_tau_xs,    Foam::STEWART_BATCH_SUPPORT_gInf_xs);
        t[Ifast_sodium_current_m_gate_m]                          = Foam::rlScalarAlgAndSupport(AV_tau_m,     AV_m_inf,     Foam::STEWART_BATCH_SUPPORT_tau_m,     Foam::STEWART_BATCH_SUPPORT_gInf_m);
        t[Ifast_sodium_current_h_gate_h]                          = Foam::rlScalarAlgAndSupport(AV_tau_h,     AV_h_inf,     Foam::STEWART_BATCH_SUPPORT_tau_h,     Foam::STEWART_BATCH_SUPPORT_gInf_h);
        t[Ifast_sodium_current_j_gate_j]                          = Foam::rlScalarAlgAndSupport(AV_tau_j,     AV_j_inf,     Foam::STEWART_BATCH_SUPPORT_tau_j,     Foam::STEWART_BATCH_SUPPORT_gInf_j);
        t[IL_type_Ca_current_d_gate_d]                            = Foam::rlScalarAlgAndSupport(AV_tau_d,     AV_d_inf,     Foam::STEWART_BATCH_SUPPORT_tau_d,     Foam::STEWART_BATCH_SUPPORT_gInf_d);
        t[IL_type_Ca_current_f_gate_f]                            = Foam::rlScalarAlgAndSupport(AV_tau_f,     AV_f_inf,     Foam::STEWART_BATCH_SUPPORT_tau_f,     Foam::STEWART_BATCH_SUPPORT_gInf_f);
        t[IL_type_Ca_current_f2_gate_f2]                          = Foam::rlScalarAlgAndSupport(AV_tau_f2,    AV_f2_inf,    Foam::STEWART_BATCH_SUPPORT_tau_f2,    Foam::STEWART_BATCH_SUPPORT_gInf_f2);
        t[IL_type_Ca_current_fCass_gate_fCass]                    = Foam::rlScalarAlgAndSupport(AV_tau_fCass, AV_fCass_inf, Foam::STEWART_BATCH_SUPPORT_tau_fCass, Foam::STEWART_BATCH_SUPPORT_gInf_fCass);
        t[Itransient_outward_current_s_gate_s]                    = Foam::rlScalarAlgAndSupport(AV_tau_s,     AV_s_inf,     Foam::STEWART_BATCH_SUPPORT_tau_s,     Foam::STEWART_BATCH_SUPPORT_gInf_s);
        t[Itransient_outward_current_r_gate_r]                    = Foam::rlScalarAlgAndSupport(AV_tau_r,     AV_r_inf,     Foam::STEWART_BATCH_SUPPORT_tau_r,     Foam::STEWART_BATCH_SUPPORT_gInf_r);

        return t;
    }();
}

#include "addToRunTimeSelectionTable.H"
#include "Pstream.H"
#include "stimulusIO.H"

#ifdef HAS_CUDA
#include <cuda_runtime.h>

namespace Foam
{
    void launchStewartBatchKernel
    (
        double t,
        const double* d_CONSTANTS,
        const double* d_CELL_CONSTANTS,
        bool useCellConstants,
        int N,
        const double* d_STATES,
        double* d_RATES,
        double* d_SUPPORT,
        bool solveVm,
        StimulusProtocolPOD stimulus
    );

    void launchStewartFixedVoltageBatchKernel
    (
        double t,
        const double* d_CONSTANTS,
        const double* d_CELL_CONSTANTS,
        bool useCellConstants,
        int N,
        const double* d_STATES,
        double* d_RATES,
        double* d_SUPPORT,
        bool solveVm,
        StimulusProtocolPOD stimulus
    );

    void launchStewartEulerStepKernel
    (
        double* d_STATES,
        const double* d_RATES,
        double dt,
        int N,
        int nStates,
        bool solveVm,
        int vmStateI
    );

    void launchStewartRushLarsenStepKernel
    (
        double* d_STATES,
        const double* d_RATES,
        const double* d_SUPPORT,
        double dt,
        int N,
        int nStates,
        bool solveVm,
        int vmStateI
    );

    void launchStewartScaleIonKernel
    (
        const double* d_SUPPORT,
        double* d_Im,
        double scale,
        int N,
        int IionSlot
    );
}

#endif // HAS_CUDA

namespace Foam
{
    defineTypeNameAndDebug(StewartBatched, 0);
    defineTypeNameAndDebug(StewartcompactBatched, 0);
    addToRunTimeSelectionTable
    (
        ionicModel,
        StewartcompactBatched,
        dictionary
    );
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
        StewartFamilyInfo()
    ),
    stimulusPOD_()
{
    ionicModel::setTissueFromDict();

    setHotPathSupportSize(NUM_STEWART_BATCH_SUPPORT);

    double initialRates[NUM_STATES] = {0.0};
    double initialStates[NUM_STATES] = {0.0};

    StewartinitConsts
    (
        CONSTANTS_.data(),
        initialRates,
        initialStates,
        tissue(),
        dict
    );

    applyIonicConstantOverrides();

    for (label cellI = 0; cellI < nCells(); ++cellI)
    {
        for (label stateI = 0; stateI < NUM_STATES; ++stateI)
        {
            state(cellI, stateI) = initialStates[stateI];
            rate(cellI, stateI) = initialRates[stateI];
        }
    }

    configurePersistentAlgebraics();
    syncAllToIO();

    if (!utilitiesMode())
    {
        setStimulusProtocolFromDict(dict);
    }
}

Foam::StewartcompactBatched::StewartcompactBatched
(
    const dictionary& dict,
    const label num,
    const scalar initialDeltaT,
    const Switch solveVmWithinODESolver
)
:
    StewartBatched(dict, num, initialDeltaT, solveVmWithinODESolver)
{}

Foam::StewartBatched::~StewartBatched() = default;


Foam::List<Foam::word> Foam::StewartBatched::supportedTissueTypes() const
{
    return {"myocyte"};
}


Foam::scalarField Foam::StewartBatched::constantsForTissue
(
    const label tissueFlag
) const
{
    scalarField constants(NUM_CONSTANTS, 0.0);
    scalarField rates(NUM_STATES, 0.0);
    scalarField states(NUM_STATES, 0.0);

    StewartinitConsts
    (
        constants.data(), rates.data(), states.data(), tissueFlag, dict()
    );

    ionicModelIO::applyConstantOverrides
    (
        constants, ioConstantNames(), NUM_CONSTANTS, dict(), type(),
        tissueFlag
    );

    return constants;
}


Foam::scalarField Foam::StewartBatched::initialStatesForTissue
(
    const label tissueFlag
) const
{
    scalarField constants(NUM_CONSTANTS, 0.0);
    scalarField rates(NUM_STATES, 0.0);
    scalarField states(NUM_STATES, 0.0);

    StewartinitConsts
    (
        constants.data(), rates.data(), states.data(), tissueFlag, dict()
    );

    return states;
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

Foam::scalar Foam::StewartBatched::ionicCurrentFromHotPathSupport
(
    const scalarUList& supportValues
) const
{
    return supportValues[STEWART_BATCH_SUPPORT_Iion_cm];
}

void Foam::StewartBatched::evaluateHotPathState
(
    const scalar modelTime,
    const scalarUList& stateValues,
    scalarUList& rateValues,
    scalarUList& supportValues
) const
{
    scalarField algebraics(NUM_ALGEBRAIC, 0.0);
    evaluateState(modelTime, stateValues, rateValues, algebraics);

    for (const auto& entry : StewartRushLarsenDispatch)
    {
        projectScalarRushLarsenEntryToSupport
        (
            entry,
            CONSTANTS_,
            algebraics,
            supportValues
        );
    }

    supportValues[STEWART_BATCH_SUPPORT_Iion_cm] = algebraics[Iion_cm];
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
    scalarField& cellConstants = constants(cellI);
    scalarField algebraics(NUM_ALGEBRAIC, 0.0);
    evaluateState(cellI, modelTime, stateValues, rateValues, algebraics);

    for (const auto& entry : StewartRushLarsenDispatch)
    {
        projectScalarRushLarsenEntryToSupport
        (
            entry,
            cellConstants,
            algebraics,
            supportValues
        );
    }

    supportValues[STEWART_BATCH_SUPPORT_Iion_cm] = algebraics[Iion_cm];
}

bool Foam::StewartBatched::rushLarsenParametersFromHotPathSupport
(
    const label stateI,
    const scalarUList& stateValues,
    const scalarUList& rateValues,
    const scalarUList& supportValues,
    scalar& steadyState,
    scalar& tau
) const
{
    if (stateI < 0 || stateI >= NUM_STATES) return false;

    const auto& entry = StewartRushLarsenDispatch[stateI];
    return resolveSupportRushLarsenEntry
    (
        entry,
        CONSTANTS_,
        supportValues,
        VSMALL,
        steadyState,
        tau
    );
}


bool Foam::StewartBatched::rushLarsenParametersFromHotPathSupport
(
    const label cellI,
    const label stateI,
    const scalarUList& stateValues,
    const scalarUList& rateValues,
    const scalarUList& supportValues,
    scalar& steadyState,
    scalar& tau
) const
{
    scalarField& cellConstants = constants(cellI);
    if (stateI < 0 || stateI >= NUM_STATES) return false;

    const auto& entry = StewartRushLarsenDispatch[stateI];
    return resolveSupportRushLarsenEntry
    (
        entry,
        cellConstants,
        supportValues,
        VSMALL,
        steadyState,
        tau
    );
}


void Foam::StewartBatched::solveODE
(
    const scalar stepStartTime,
    const scalar deltaT,
    const scalarField& Vm,
    scalarField& Im
)
{
    solveODEImpl(*this, stepStartTime, deltaT, Vm, Im);
}

void Foam::StewartcompactBatched::solveODE
(
    const scalar stepStartTime,
    const scalar deltaT,
    const scalarField& Vm,
    scalarField& Im
)
{
#ifdef HAS_CUDA
    if (useDevice_ && !utilitiesMode())
    {
        solveOnDevice(stepStartTime, deltaT, Vm, Im);
        return;
    }
#endif
    solveODEImpl(*this, stepStartTime, deltaT, Vm, Im);
}

#ifdef HAS_CUDA
Foam::configuredBatchedIonicModel::sharedDeviceKernels
Foam::StewartcompactBatched::sharedDevice() const
{
    sharedDeviceKernels kernels;
    const StimulusProtocolPOD stimulus = stimulusIO::toPOD(stimulusProtocol());
    kernels.rates = [this, stimulus](double t, const double*)
    {
        launchStewartBatchKernel
        (
            t, cuda_.d_constants, cuda_.d_cellConstants,
            hasHeterogeneousConstants(), int(nCells()),
            cuda_.d_states, cuda_.d_rates, cuda_.d_support,
            solveVmWithinODESolver(), stimulus
        );
    };
    kernels.rushLarsenStep = launchStewartRushLarsenStepKernel;
    kernels.current = launchStewartScaleIonKernel;
    kernels.currentScale = 1.0;
    kernels.currentSlot = STEWART_BATCH_SUPPORT_Iion_cm;
    return kernels;
}


void Foam::StewartcompactBatched::solveOnDevice
(
    const scalar stepStartTime,
    const scalar deltaT,
    const scalarField& Vm,
    scalarField& Im
)
{
    const label N = nCells();
    if (N == 0)
    {
        clearVmRate();
        return;
    }
    announceCudaExecution();
    const label nSub = nSubsteps();
    const scalar dtModel = deltaT*timeScaleFactor();
    const scalar dtSubstep = dtModel/scalar(nSub);
    const scalar tStart = stepStartTime*timeScaleFactor();
    const bool solveVm = solveVmWithinODESolver();
    const bool useVmExtrapolant = hasVmRate() && !solveVm;
    const bool fixedVoltageRushLarsen = canReuseVoltageGateSupport();
    scalarField vmStateStart;
    scalarField vmStateRate;

    if (useVmExtrapolant)
    {
        vmStateStart.setSize(N);
        vmStateRate.setSize(N);
        for (label cellI = 0; cellI < N; ++cellI)
        {
            const scalar vmStart = vmToState(Vm[cellI]);
            const scalar vmEnd =
                vmToState(Vm[cellI] + VmRateSI(cellI)*deltaT);
            vmStateStart[cellI] = vmStart;
            vmStateRate[cellI] =
                (mag(dtModel) > VSMALL)
              ? (vmEnd - vmStart)/dtModel
              : 0.0;
        }
    }

    stimulusPOD_ = stimulusIO::toPOD(stimulusProtocol());

    if (!solveVm)
    {
        for (label cellI = 0; cellI < N; ++cellI)
        {
            state(cellI, membrane_V) = vmToState(Vm[cellI]);
        }
    }

    markIODirty();
    setIOEvaluationModelTime(tStart);

    prepareCudaStorage(CONSTANTS_);
    uploadHeterogeneousConstants(cuda_);
    if (useVmExtrapolant)
    {
        cuda_.uploadVmExtrapolant
        (
            vmStateStart.cdata(),
            vmStateRate.cdata(),
            static_cast<std::size_t>(N)
        );
    }

    if (cuda_.hostDirty)
    {
        cuda_.syncStatesHostToDevice
        (
            statesSoAData(),
            static_cast<std::size_t>(NUM_STATES),
            static_cast<std::size_t>(N)
        );
    }
    else if (!solveVm)
    {
        const std::size_t vmStateI =
            static_cast<std::size_t>(voltageStateIndex());
        cuda_.syncStateSliceHostToDevice
        (
            statesSoAData() + vmStateI*static_cast<std::size_t>(N),
            vmStateI,
            static_cast<std::size_t>(N)
        );
    }

    for (label sub = 0; sub < nSub; ++sub)
    {
        const scalar tSub = tStart + scalar(sub)*dtSubstep;
        if (useVmExtrapolant)
        {
            cuda_.applyVmExtrapolant
            (
                static_cast<double>(tSub),
                static_cast<double>(tStart),
                static_cast<std::size_t>(voltageStateIndex()),
                static_cast<std::size_t>(N)
            );
        }
        const auto launch = fixedVoltageRushLarsen && sub > 0
            ? launchStewartFixedVoltageBatchKernel : launchStewartBatchKernel;
        launch
        (
            tSub, cuda_.d_constants, cuda_.d_cellConstants, hasHeterogeneousConstants(), static_cast<int>(N),
            cuda_.d_states, cuda_.d_rates, cuda_.d_support,
            solveVm, stimulusPOD_
        );
        if (useEulerIntegrator())
        {
            launchStewartEulerStepKernel
            (
                cuda_.d_states, cuda_.d_rates,
                static_cast<double>(dtSubstep),
                static_cast<int>(N),
                static_cast<int>(NUM_STATES),
                solveVm,
                static_cast<int>(membrane_V)
            );
        }
        else
        {
            const auto rushLarsenStep = [&](const scalar dtStage)
            {
                launchStewartRushLarsenStepKernel
                (
                    cuda_.d_states, cuda_.d_rates, cuda_.d_support,
                    static_cast<double>(dtStage), static_cast<int>(N), static_cast<int>(NUM_STATES), solveVm, static_cast<int>(membrane_V)
                );
            };
            if (useRushLarsen2())
            {
                // Half step, rates at the midpoint, full step from the start state
                rushLarsen2SubstepOnDevice
                (
                    tSub, dtSubstep, tStart, useVmExtrapolant,
                    {},
                    [&](const scalar tMid)
                    {
                        (fixedVoltageRushLarsen ? launchStewartFixedVoltageBatchKernel : launchStewartBatchKernel)
                        (
                            tMid, cuda_.d_constants, cuda_.d_cellConstants, hasHeterogeneousConstants(), static_cast<int>(N), cuda_.d_states, cuda_.d_rates, cuda_.d_support, solveVm, stimulusPOD_
                        );
                    },
                    rushLarsenStep
                );
            }
            else
            {
                rushLarsenStep(dtSubstep);
            }
        }
    }

    if (useVmExtrapolant)
    {
        cuda_.applyVmExtrapolant
        (
            static_cast<double>(tStart + dtModel),
            static_cast<double>(tStart),
            static_cast<std::size_t>(voltageStateIndex()),
            static_cast<std::size_t>(N)
        );
    }
    const auto launchEndpoint = fixedVoltageRushLarsen
        ? launchStewartFixedVoltageBatchKernel : launchStewartBatchKernel;
    launchEndpoint
    (
        tStart + dtModel, cuda_.d_constants, cuda_.d_cellConstants, hasHeterogeneousConstants(), static_cast<int>(N),
        cuda_.d_states, cuda_.d_rates, cuda_.d_support,
        solveVm, stimulusPOD_
    );
    launchStewartScaleIonKernel
    (
        cuda_.d_support, cuda_.d_Im, 1.0,
        static_cast<int>(N),
        static_cast<int>(STEWART_BATCH_SUPPORT_Iion_cm)
    );
    cuda_.downloadIm(Im.data(), static_cast<std::size_t>(N));
    cuda_.deviceDirty = true;
    setIOEvaluationModelTime(tStart + dtModel);
    clearVmRate();
}
#endif // HAS_CUDA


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
