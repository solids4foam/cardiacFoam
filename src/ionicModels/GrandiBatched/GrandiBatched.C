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

#include "GrandiBatched.H"
#include "Grandi_2011Batch.H"
#include "batchedRushLarsenEntry.H"
#include <array>
#include <cmath>

namespace Foam
{
    const ionicModelFamilyInfo& GrandiFamilyInfo();
}

namespace
{
    const std::array<Foam::batchedRushLarsenEntry, NUM_STATES>
    GrandiRushLarsenDispatch = []()
    {
        std::array<Foam::batchedRushLarsenEntry, NUM_STATES> t{};
        t.fill(Foam::rlNone());

        t[Ikr_xr]       = Foam::rlScalarAlgAndSupport(AV_ikr_xr_tau,       AV_ikr_xr_inf,       Foam::GRANDI_BATCH_SUPPORT_tau_Ikr_xr,       Foam::GRANDI_BATCH_SUPPORT_gInf_Ikr_xr);
        t[Iks_xs]       = Foam::rlScalarAlgAndSupport(AV_iks_xs_tau,        AV_iks_xs_inf,        Foam::GRANDI_BATCH_SUPPORT_tau_Iks_xs,       Foam::GRANDI_BATCH_SUPPORT_gInf_Iks_xs);
        t[Ikur_ikur_r]  = Foam::rlScalarAlgAndSupport(AV_ikur_r_tau,        AV_ikur_r_inf,        Foam::GRANDI_BATCH_SUPPORT_tau_Ikur_ikur_r,  Foam::GRANDI_BATCH_SUPPORT_gInf_Ikur_ikur_r);
        t[Ikur_s]       = Foam::rlScalarAlgAndSupport(AV_ikur_s_tau,        AV_ikur_s_inf,        Foam::GRANDI_BATCH_SUPPORT_tau_Ikur_s,       Foam::GRANDI_BATCH_SUPPORT_gInf_Ikur_s);
        t[Ina_h]        = Foam::rlScalarAlgAndSupport(AV_ina_h_tau,         AV_ina_h_inf,         Foam::GRANDI_BATCH_SUPPORT_tau_Ina_h,        Foam::GRANDI_BATCH_SUPPORT_gInf_Ina_h);
        t[Ina_j]        = Foam::rlScalarAlgAndSupport(AV_ina_j_tau,         AV_ina_j_inf,         Foam::GRANDI_BATCH_SUPPORT_tau_Ina_j,        Foam::GRANDI_BATCH_SUPPORT_gInf_Ina_j);
        t[Ina_m]        = Foam::rlScalarAlgAndSupport(AV_ina_m_tau,         AV_ina_m_inf,         Foam::GRANDI_BATCH_SUPPORT_tau_Ina_m,        Foam::GRANDI_BATCH_SUPPORT_gInf_Ina_m);
        t[Inal_hl]      = Foam::rlScalarConstTauAlgInfAndSupport(AC_inal_hl_tau, AV_inal_hl_inf, Foam::GRANDI_BATCH_SUPPORT_tau_Inal_hl, Foam::GRANDI_BATCH_SUPPORT_gInf_Inal_hl);
        t[Inal_ml]      = Foam::rlScalarAlgAndSupport(AV_inal_ml_tau,       AV_inal_ml_inf,       Foam::GRANDI_BATCH_SUPPORT_tau_Inal_ml,      Foam::GRANDI_BATCH_SUPPORT_gInf_Inal_ml);
        t[Ical_d]       = Foam::rlScalarAlgAndSupport(AV_ical_d_tau,        AV_ical_d_inf,        Foam::GRANDI_BATCH_SUPPORT_tau_Ical_d,       Foam::GRANDI_BATCH_SUPPORT_gInf_Ical_d);
        t[Ical_f]       = Foam::rlScalarAlgAndSupport(AV_ical_f_tau,        AV_ical_f_inf,        Foam::GRANDI_BATCH_SUPPORT_tau_Ical_f,       Foam::GRANDI_BATCH_SUPPORT_gInf_Ical_f);
        t[Ical_fCaB_jn] = Foam::rlScalarAlgAndSupport(AV_ical_fCaB_jn_tau, AV_ical_fCaB_jn_inf, Foam::GRANDI_BATCH_SUPPORT_tau_Ical_fCaB_jn, Foam::GRANDI_BATCH_SUPPORT_gInf_Ical_fCaB_jn);
        t[Ical_fCaB_sl] = Foam::rlScalarAlgAndSupport(AV_ical_fCaB_sl_tau, AV_ical_fCaB_sl_inf, Foam::GRANDI_BATCH_SUPPORT_tau_Ical_fCaB_sl, Foam::GRANDI_BATCH_SUPPORT_gInf_Ical_fCaB_sl);
        t[Ito_x]        = Foam::rlScalarAlgAndSupport(AV_ito_x_tau,         AV_ito_x_inf,         Foam::GRANDI_BATCH_SUPPORT_tau_Ito_x,        Foam::GRANDI_BATCH_SUPPORT_gInf_Ito_x);
        t[Ito_y]        = Foam::rlScalarAlgAndSupport(AV_ito_y_tau,         AV_ito_y_inf,         Foam::GRANDI_BATCH_SUPPORT_tau_Ito_y,        Foam::GRANDI_BATCH_SUPPORT_gInf_Ito_y);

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
    void launchGrandiBatchKernel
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

    void launchGrandiFixedVoltageBatchKernel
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

    void launchGrandiEulerStepKernel
    (
        double* d_STATES,
        const double* d_RATES,
        double dt,
        int N,
        int nStates,
        bool solveVm,
        int vmStateI
    );

    void launchGrandiRushLarsenStepKernel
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

    void launchGrandiScaleIonKernel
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
    defineTypeNameAndDebug(GrandiBatched, 0);
    defineTypeNameAndDebug(GrandicompactBatched, 0);
    addToRunTimeSelectionTable
    (
        ionicModel,
        GrandicompactBatched,
        dictionary
    );
}

Foam::GrandiBatched::GrandiBatched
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
        GrandiFamilyInfo()
    ),
    stimulusPOD_()
{
    ionicModel::setTissueFromDict();

    double initialRates[NUM_STATES] = {0.0};
    double initialStates[NUM_STATES] = {0.0};

    GrandiinitConsts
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

    setHotPathSupportSize(NUM_GRANDI_BATCH_SUPPORT);
}

Foam::GrandicompactBatched::GrandicompactBatched
(
    const dictionary& dict,
    const label num,
    const scalar initialDeltaT,
    const Switch solveVmWithinODESolver
)
:
    GrandiBatched(dict, num, initialDeltaT, solveVmWithinODESolver)
{}

Foam::GrandiBatched::~GrandiBatched() = default;


Foam::List<Foam::word> Foam::GrandiBatched::supportedTissueTypes() const
{
    return {"myocyte"};
}


Foam::scalarField Foam::GrandiBatched::constantsForTissue
(
    const label tissueFlag
) const
{
    scalarField constants(NUM_CONSTANTS, 0.0);
    scalarField rates(NUM_STATES, 0.0);
    scalarField states(NUM_STATES, 0.0);

    GrandiinitConsts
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


Foam::scalarField Foam::GrandiBatched::initialStatesForTissue
(
    const label tissueFlag
) const
{
    scalarField constants(NUM_CONSTANTS, 0.0);
    scalarField rates(NUM_STATES, 0.0);
    scalarField states(NUM_STATES, 0.0);

    GrandiinitConsts
    (
        constants.data(), rates.data(), states.data(), tissueFlag, dict()
    );

    return states;
}

void Foam::GrandiBatched::evaluateState
(
    const scalar modelTime,
    const scalarUList& stateValues,
    scalarUList& rateValues,
    scalarUList& algebraicValues
) const
{
    GrandicomputeVariables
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


void Foam::GrandiBatched::evaluateState
(
    const label cellI,
    const scalar modelTime,
    const scalarUList& stateValues,
    scalarUList& rateValues,
    scalarUList& algebraicValues
) const
{
    scalarField& cellConstants = constants(cellI);
    GrandicomputeVariables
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

Foam::scalar Foam::GrandiBatched::ionicCurrentFromHotPathSupport
(
    const scalarUList& supportValues
) const
{
    return supportValues[GRANDI_BATCH_SUPPORT_Iion_cm];
}

void Foam::GrandiBatched::evaluateHotPathState
(
    const scalar modelTime,
    const scalarUList& stateValues,
    scalarUList& rateValues,
    scalarUList& supportValues
) const
{
    scalarField algebraics(NUM_ALGEBRAIC, 0.0);
    evaluateState(modelTime, stateValues, rateValues, algebraics);

    for (const auto& entry : GrandiRushLarsenDispatch)
    {
        projectScalarRushLarsenEntryToSupport
        (
            entry,
            CONSTANTS_,
            algebraics,
            supportValues
        );
    }

    supportValues[GRANDI_BATCH_SUPPORT_Iion_cm] = algebraics[Iion_cm];

    const GrandiFastStateDerivatives dfdy =
        GrandiFastStateSelfDerivatives
        (
            CONSTANTS_.cdata(),
            stateValues[Ca_i],
            stateValues[Ca_sr],
            stateValues[Csqn],
            stateValues[buffCa_SLL_jn],
            stateValues[buffCa_SLH_jn],
            stateValues[buffCa_SLL_sl],
            stateValues[buffCa_SLH_sl],
            stateValues[ryr_o]
        );
    supportValues[GRANDI_BATCH_SUPPORT_dfdy_Ca_jn] = dfdy.Ca_jn;
    supportValues[GRANDI_BATCH_SUPPORT_dfdy_Ca_sl] = dfdy.Ca_sl;
    supportValues[GRANDI_BATCH_SUPPORT_dfdy_Ca_sr] = dfdy.Ca_sr;
    supportValues[GRANDI_BATCH_SUPPORT_dfdy_Csqn] = dfdy.Csqn;
    supportValues[GRANDI_BATCH_SUPPORT_dfdy_Ca_sr_Csqn] = dfdy.Ca_sr_Csqn;
    supportValues[GRANDI_BATCH_SUPPORT_dfdy_Csqn_Ca_sr] = dfdy.Csqn_Ca_sr;
}


void Foam::GrandiBatched::evaluateHotPathState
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

    for (const auto& entry : GrandiRushLarsenDispatch)
    {
        projectScalarRushLarsenEntryToSupport
        (
            entry,
            cellConstants,
            algebraics,
            supportValues
        );
    }

    supportValues[GRANDI_BATCH_SUPPORT_Iion_cm] = algebraics[Iion_cm];

    const GrandiFastStateDerivatives dfdy =
        GrandiFastStateSelfDerivatives
        (
            cellConstants.cdata(),
            stateValues[Ca_i],
            stateValues[Ca_sr],
            stateValues[Csqn],
            stateValues[buffCa_SLL_jn],
            stateValues[buffCa_SLH_jn],
            stateValues[buffCa_SLL_sl],
            stateValues[buffCa_SLH_sl],
            stateValues[ryr_o]
        );
    supportValues[GRANDI_BATCH_SUPPORT_dfdy_Ca_jn] = dfdy.Ca_jn;
    supportValues[GRANDI_BATCH_SUPPORT_dfdy_Ca_sl] = dfdy.Ca_sl;
    supportValues[GRANDI_BATCH_SUPPORT_dfdy_Ca_sr] = dfdy.Ca_sr;
    supportValues[GRANDI_BATCH_SUPPORT_dfdy_Csqn] = dfdy.Csqn;
    supportValues[GRANDI_BATCH_SUPPORT_dfdy_Ca_sr_Csqn] = dfdy.Ca_sr_Csqn;
    supportValues[GRANDI_BATCH_SUPPORT_dfdy_Csqn_Ca_sr] = dfdy.Csqn_Ca_sr;
}

bool Foam::GrandiBatched::coupledPairSupport
(
    const label pairI,
    label& stateA,
    label& stateB,
    label& slotAA,
    label& slotAB,
    label& slotBA,
    label& slotBB
) const
{
    // SR calcium and calsequestrin exchange calcium much faster than the
    // step: advanced together
    if (pairI != 0)
    {
        return false;
    }

    stateA = Ca_sr;
    stateB = Csqn;
    slotAA = GRANDI_BATCH_SUPPORT_dfdy_Ca_sr;
    slotAB = GRANDI_BATCH_SUPPORT_dfdy_Ca_sr_Csqn;
    slotBA = GRANDI_BATCH_SUPPORT_dfdy_Csqn_Ca_sr;
    slotBB = GRANDI_BATCH_SUPPORT_dfdy_Csqn;
    return true;
}


bool Foam::GrandiBatched::selfDerivativeFromHotPathSupport
(
    const label stateI,
    const scalarUList& supportValues,
    scalar& selfDerivative
) const
{
    switch (stateI)
    {
        case Ca_jn:
            selfDerivative = supportValues[GRANDI_BATCH_SUPPORT_dfdy_Ca_jn];
            return true;
        case Ca_sl:
            selfDerivative = supportValues[GRANDI_BATCH_SUPPORT_dfdy_Ca_sl];
            return true;
        case Ca_sr:
            selfDerivative = supportValues[GRANDI_BATCH_SUPPORT_dfdy_Ca_sr];
            return true;
        case Csqn:
            selfDerivative = supportValues[GRANDI_BATCH_SUPPORT_dfdy_Csqn];
            return true;
        default:
            return false;
    }
}

bool Foam::GrandiBatched::rushLarsenParametersFromHotPathSupport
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

    const auto& entry = GrandiRushLarsenDispatch[stateI];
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


bool Foam::GrandiBatched::rushLarsenParametersFromHotPathSupport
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

    const auto& entry = GrandiRushLarsenDispatch[stateI];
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


void Foam::GrandiBatched::solveODE
(
    const scalar stepStartTime,
    const scalar deltaT,
    const scalarField& Vm,
    scalarField& Im
)
{
    solveODEImpl(*this, stepStartTime, deltaT, Vm, Im);
}

void Foam::GrandicompactBatched::solveODE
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
Foam::GrandicompactBatched::sharedDevice() const
{
    sharedDeviceKernels kernels;
    const StimulusProtocolPOD stimulus = stimulusIO::toPOD(stimulusProtocol());
    kernels.rates = [this, stimulus](double t, const double*)
    {
        launchGrandiBatchKernel
        (
            t, cuda_.d_constants, cuda_.d_cellConstants,
            hasHeterogeneousConstants(), int(nCells()),
            cuda_.d_states, cuda_.d_rates, cuda_.d_support,
            solveVmWithinODESolver(), stimulus
        );
    };
    kernels.rushLarsenStep = launchGrandiRushLarsenStepKernel;
    kernels.current = launchGrandiScaleIonKernel;
    kernels.currentScale = 1.0;
    kernels.currentSlot = GRANDI_BATCH_SUPPORT_Iion_cm;
    return kernels;
}


void Foam::GrandicompactBatched::solveOnDevice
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
            ? launchGrandiFixedVoltageBatchKernel : launchGrandiBatchKernel;
        launch
        (
            tSub, cuda_.d_constants, cuda_.d_cellConstants, hasHeterogeneousConstants(), static_cast<int>(N),
            cuda_.d_states, cuda_.d_rates, cuda_.d_support,
            solveVm, stimulusPOD_
        );
        if (useEulerIntegrator())
        {
            launchGrandiEulerStepKernel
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
                launchGrandiRushLarsenStepKernel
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
                    {{Ca_jn, GRANDI_BATCH_SUPPORT_dfdy_Ca_jn}, {Ca_sl, GRANDI_BATCH_SUPPORT_dfdy_Ca_sl}, {Ca_sr, GRANDI_BATCH_SUPPORT_dfdy_Ca_sr}, {Csqn, GRANDI_BATCH_SUPPORT_dfdy_Csqn}},
                    [&](const scalar tMid)
                    {
                        (fixedVoltageRushLarsen ? launchGrandiFixedVoltageBatchKernel : launchGrandiBatchKernel)
                        (
                            tMid, cuda_.d_constants, cuda_.d_cellConstants, hasHeterogeneousConstants(), static_cast<int>(N), cuda_.d_states, cuda_.d_rates, cuda_.d_support, solveVm, stimulusPOD_
                        );
                    },
                    rushLarsenStep,
                    {
                        {Ca_sr, Csqn, GRANDI_BATCH_SUPPORT_dfdy_Ca_sr_Csqn},
                        {Csqn, Ca_sr, GRANDI_BATCH_SUPPORT_dfdy_Csqn_Ca_sr}
                    }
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
        ? launchGrandiFixedVoltageBatchKernel : launchGrandiBatchKernel;
    launchEndpoint
    (
        tStart + dtModel, cuda_.d_constants, cuda_.d_cellConstants, hasHeterogeneousConstants(), static_cast<int>(N),
        cuda_.d_states, cuda_.d_rates, cuda_.d_support,
        solveVm, stimulusPOD_
    );
    launchGrandiScaleIonKernel
    (
        cuda_.d_support, cuda_.d_Im, 1.0,
        static_cast<int>(N),
        static_cast<int>(GRANDI_BATCH_SUPPORT_Iion_cm)
    );
    cuda_.downloadIm(Im.data(), static_cast<std::size_t>(N));
    cuda_.deviceDirty = true;
    setIOEvaluationModelTime(tStart + dtModel);
    clearVmRate();
}
#endif // HAS_CUDA


void Foam::GrandiBatched::derivatives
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
