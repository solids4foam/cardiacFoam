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

#include "CourtemancheBatched.H"
#include "batchedRushLarsenEntry.H"
#include <array>
#include <cmath>

namespace Foam
{
    const ionicModelFamilyInfo& CourtemancheFamilyInfo();
}

namespace
{
    const std::array<Foam::batchedRushLarsenEntry, NUM_STATES>
    CourtemancheRushLarsenDispatch = []()
    {
        std::array<Foam::batchedRushLarsenEntry, NUM_STATES> t{};
        t.fill(Foam::rlNone());

        t[ina_m]    = Foam::rlScalarAlgAndSupport(AV_ina_m_tau,  AV_ina_m_inf,  Foam::COURTEMANCHE_BATCH_SUPPORT_tau_m,       Foam::COURTEMANCHE_BATCH_SUPPORT_gInf_m);
        t[ina_h]    = Foam::rlScalarAlgAndSupport(AV_ina_h_tau,  AV_ina_h_inf,  Foam::COURTEMANCHE_BATCH_SUPPORT_tau_h,       Foam::COURTEMANCHE_BATCH_SUPPORT_gInf_h);
        t[ina_j]    = Foam::rlScalarAlgAndSupport(AV_ina_j_tau,  AV_ina_j_inf,  Foam::COURTEMANCHE_BATCH_SUPPORT_tau_j,       Foam::COURTEMANCHE_BATCH_SUPPORT_gInf_j);
        t[ical_d]   = Foam::rlScalarAlgAndSupport(AV_ical_d_tau, AV_ical_d_inf, Foam::COURTEMANCHE_BATCH_SUPPORT_tau_d,       Foam::COURTEMANCHE_BATCH_SUPPORT_gInf_d);
        t[ical_f]   = Foam::rlScalarAlgAndSupport(AV_ical_f_tau, AV_ical_f_inf, Foam::COURTEMANCHE_BATCH_SUPPORT_tau_f,       Foam::COURTEMANCHE_BATCH_SUPPORT_gInf_f);
        t[ical_fCa] = Foam::rlScalarConstTauAlgInfAndSupport(AC_ical_fCa_tau, AV_ical_fCa_inf, Foam::COURTEMANCHE_BATCH_SUPPORT_tau_fCa, Foam::COURTEMANCHE_BATCH_SUPPORT_gInf_fCa);
        t[ito_oa]   = Foam::rlScalarAlgAndSupport(AV_ito_oa_tau, AV_ito_oa_inf, Foam::COURTEMANCHE_BATCH_SUPPORT_tau_oa,      Foam::COURTEMANCHE_BATCH_SUPPORT_gInf_oa);
        t[ito_oi]   = Foam::rlScalarAlgAndSupport(AV_ito_oi_tau, AV_ito_oi_inf, Foam::COURTEMANCHE_BATCH_SUPPORT_tau_oi,      Foam::COURTEMANCHE_BATCH_SUPPORT_gInf_oi);
        t[ikur_ua]  = Foam::rlScalarAlgAndSupport(AV_ikur_ua_tau, AV_ikur_ua_inf, Foam::COURTEMANCHE_BATCH_SUPPORT_tau_ua,    Foam::COURTEMANCHE_BATCH_SUPPORT_gInf_ua);
        t[ikur_ui]  = Foam::rlScalarAlgAndSupport(AV_ikur_ui_tau, AV_ikur_ui_inf, Foam::COURTEMANCHE_BATCH_SUPPORT_tau_ui,    Foam::COURTEMANCHE_BATCH_SUPPORT_gInf_ui);
        t[ikr_xr]   = Foam::rlScalarAlgAndSupport(AV_ikr_xr_tau, AV_ikr_xr_inf, Foam::COURTEMANCHE_BATCH_SUPPORT_tau_xr,      Foam::COURTEMANCHE_BATCH_SUPPORT_gInf_xr);
        t[iks_xs]   = Foam::rlScalarAlgAndSupport(AV_iks_xs_tau, AV_iks_xs_inf, Foam::COURTEMANCHE_BATCH_SUPPORT_tau_xs,      Foam::COURTEMANCHE_BATCH_SUPPORT_gInf_xs);
        t[cajsr_u]  = Foam::rlScalarConstTauAlgInfAndSupport(AC_cajsr_u_tau, AV_cajsr_u_inf, Foam::COURTEMANCHE_BATCH_SUPPORT_tau_cajsr_u, Foam::COURTEMANCHE_BATCH_SUPPORT_gInf_cajsr_u);
        t[cajsr_w]  = Foam::rlScalarAlgAndSupport(AV_cajsr_w_tau, AV_cajsr_w_inf, Foam::COURTEMANCHE_BATCH_SUPPORT_tau_cajsr_w, Foam::COURTEMANCHE_BATCH_SUPPORT_gInf_cajsr_w);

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
    void launchCourtemancheBatchKernel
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

    void launchCourtemancheFixedVoltageBatchKernel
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

    void launchCourtemancheEulerStepKernel
    (
        double* d_STATES,
        const double* d_RATES,
        double dt,
        int N,
        int nStates,
        bool solveVm,
        int vmStateI
    );

    void launchCourtemancheRushLarsenStepKernel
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

    void launchCourtemancheScaleIonKernel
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
    defineTypeNameAndDebug(CourtemancheBatched, 0);
    defineTypeNameAndDebug(CourtemanchecompactBatched, 0);
    addToRunTimeSelectionTable
    (
        ionicModel,
        CourtemanchecompactBatched,
        dictionary
    );
}

Foam::CourtemancheBatched::CourtemancheBatched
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
        CourtemancheFamilyInfo()
    ),
    stimulusPOD_()
{
    ionicModel::setTissueFromDict();

    setHotPathSupportSize(NUM_COURTEMANCHE_BATCH_SUPPORT);

    double initialRates[NUM_STATES] = {0.0};
    double initialStates[NUM_STATES] = {0.0};

    CourtemancheinitConsts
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

Foam::CourtemanchecompactBatched::CourtemanchecompactBatched
(
    const dictionary& dict,
    const label num,
    const scalar initialDeltaT,
    const Switch solveVmWithinODESolver
)
:
    CourtemancheBatched(dict, num, initialDeltaT, solveVmWithinODESolver)
{}

Foam::CourtemancheBatched::~CourtemancheBatched() = default;


Foam::List<Foam::word> Foam::CourtemancheBatched::supportedTissueTypes() const
{
    return {"myocyte"};
}


Foam::scalarField Foam::CourtemancheBatched::constantsForTissue
(
    const label tissueFlag
) const
{
    scalarField constants(NUM_CONSTANTS, 0.0);
    scalarField rates(NUM_STATES, 0.0);
    scalarField states(NUM_STATES, 0.0);

    CourtemancheinitConsts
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


Foam::scalarField Foam::CourtemancheBatched::initialStatesForTissue
(
    const label tissueFlag
) const
{
    scalarField constants(NUM_CONSTANTS, 0.0);
    scalarField rates(NUM_STATES, 0.0);
    scalarField states(NUM_STATES, 0.0);

    CourtemancheinitConsts
    (
        constants.data(), rates.data(), states.data(), tissueFlag, dict()
    );

    return states;
}

void Foam::CourtemancheBatched::evaluateState
(
    const scalar modelTime,
    const scalarUList& stateValues,
    scalarUList& rateValues,
    scalarUList& algebraicValues
) const
{
    CourtemanchecomputeVariables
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


void Foam::CourtemancheBatched::evaluateState
(
    const label cellI,
    const scalar modelTime,
    const scalarUList& stateValues,
    scalarUList& rateValues,
    scalarUList& algebraicValues
) const
{
    scalarField& cellConstants = constants(cellI);
    CourtemanchecomputeVariables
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

Foam::scalar Foam::CourtemancheBatched::ionicCurrentFromHotPathSupport
(
    const scalarUList& supportValues
) const
{
    return supportValues[COURTEMANCHE_BATCH_SUPPORT_Iion_cm];
}

void Foam::CourtemancheBatched::evaluateHotPathState
(
    const scalar modelTime,
    const scalarUList& stateValues,
    scalarUList& rateValues,
    scalarUList& supportValues
) const
{
    scalarField algebraics(NUM_ALGEBRAIC, 0.0);
    evaluateState(modelTime, stateValues, rateValues, algebraics);

    for (const auto& entry : CourtemancheRushLarsenDispatch)
    {
        projectScalarRushLarsenEntryToSupport
        (
            entry,
            CONSTANTS_,
            algebraics,
            supportValues
        );
    }

    const scalar Irel =
        CONSTANTS_[AC_K_rel]
       *stateValues[cajsr_u]*stateValues[cajsr_u]
       *stateValues[cajsr_v]
       *stateValues[cajsr_w]
       *(stateValues[calcium_CaRel] - stateValues[calcium_Cai]);

    const scalar Fn =
        1e-12*CONSTANTS_[AC_V_rel]*Irel
      - 5e-13/CONSTANTS_[AC_F]
       *(0.5*algebraics[AV_ICaL] - 0.2*algebraics[AV_INaCa])
       *CONSTANTS_[AC_Cm];

    supportValues[COURTEMANCHE_BATCH_SUPPORT_gInf_cajsr_v] =
        1.0 - 1.0
       /(1.0 + std::exp(-(Fn - 0.2*CONSTANTS_[AC_c1])/CONSTANTS_[AC_c2]));

    supportValues[COURTEMANCHE_BATCH_SUPPORT_tau_cajsr_v] =
        1.91 + 2.09
       /(1.0 + std::exp(-(Fn - CONSTANTS_[AC_c1])/CONSTANTS_[AC_c2]));

    supportValues[COURTEMANCHE_BATCH_SUPPORT_Iion_cm] = algebraics[Iion_cm];
}


void Foam::CourtemancheBatched::evaluateHotPathState
(
    const label cellI,
    const scalar modelTime,
    const scalarUList& stateValues,
    scalarUList& rateValues,
    scalarUList& supportValues
) const
{
    const StimulusProtocolPOD stimulus =
        stimulusIO::toPOD(stimulusProtocol());

    CourtemancheComputeVariablesBatch
    (
        modelTime,
        constants(cellI).data(),
        1,
        0,
        1,
        const_cast<scalarUList&>(stateValues).data(),
        rateValues.data(),
        supportValues.data(),
        solveVmWithinODESolver(),
        stimulus
    );
}

bool Foam::CourtemancheBatched::rushLarsenParametersFromHotPathSupport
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

    if (stateI == cajsr_v)
    {
        tau = supportValues[COURTEMANCHE_BATCH_SUPPORT_tau_cajsr_v];
        steadyState = supportValues[COURTEMANCHE_BATCH_SUPPORT_gInf_cajsr_v];
        return validRushLarsenParameters(tau, steadyState);
    }

    const auto& entry = CourtemancheRushLarsenDispatch[stateI];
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


bool Foam::CourtemancheBatched::rushLarsenParametersFromHotPathSupport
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

    if (stateI == cajsr_v)
    {
        tau = supportValues[COURTEMANCHE_BATCH_SUPPORT_tau_cajsr_v];
        steadyState = supportValues[COURTEMANCHE_BATCH_SUPPORT_gInf_cajsr_v];
        return validRushLarsenParameters(tau, steadyState);
    }

    const auto& entry = CourtemancheRushLarsenDispatch[stateI];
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


void Foam::CourtemancheBatched::solveODE
(
    const scalar stepStartTime,
    const scalar deltaT,
    const scalarField& Vm,
    scalarField& Im
)
{
    solveODEImpl(*this, stepStartTime, deltaT, Vm, Im);
}

void Foam::CourtemanchecompactBatched::solveODE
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
Foam::CourtemanchecompactBatched::sharedDevice() const
{
    sharedDeviceKernels kernels;
    const StimulusProtocolPOD stimulus = stimulusIO::toPOD(stimulusProtocol());
    kernels.rates = [this, stimulus](double t, const double*)
    {
        launchCourtemancheBatchKernel
        (
            t, cuda_.d_constants, cuda_.d_cellConstants,
            hasHeterogeneousConstants(), int(nCells()),
            cuda_.d_states, cuda_.d_rates, cuda_.d_support,
            solveVmWithinODESolver(), stimulus
        );
    };
    kernels.rushLarsenStep = launchCourtemancheRushLarsenStepKernel;
    kernels.current = launchCourtemancheScaleIonKernel;
    kernels.currentScale = 1.0;
    kernels.currentSlot = COURTEMANCHE_BATCH_SUPPORT_Iion_cm;
    return kernels;
}


void Foam::CourtemanchecompactBatched::solveOnDevice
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
            ? launchCourtemancheFixedVoltageBatchKernel : launchCourtemancheBatchKernel;
        launch
        (
            tSub, cuda_.d_constants, cuda_.d_cellConstants, hasHeterogeneousConstants(), static_cast<int>(N),
            cuda_.d_states, cuda_.d_rates, cuda_.d_support,
            solveVm, stimulusPOD_
        );
        if (useEulerIntegrator())
        {
            launchCourtemancheEulerStepKernel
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
                launchCourtemancheRushLarsenStepKernel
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
                        (fixedVoltageRushLarsen ? launchCourtemancheFixedVoltageBatchKernel : launchCourtemancheBatchKernel)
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
        ? launchCourtemancheFixedVoltageBatchKernel : launchCourtemancheBatchKernel;
    launchEndpoint
    (
        tStart + dtModel, cuda_.d_constants, cuda_.d_cellConstants, hasHeterogeneousConstants(), static_cast<int>(N),
        cuda_.d_states, cuda_.d_rates, cuda_.d_support,
        solveVm, stimulusPOD_
    );
    launchCourtemancheScaleIonKernel
    (
        cuda_.d_support, cuda_.d_Im, 1.0,
        static_cast<int>(N),
        static_cast<int>(COURTEMANCHE_BATCH_SUPPORT_Iion_cm)
    );
    cuda_.downloadIm(Im.data(), static_cast<std::size_t>(N));
    cuda_.deviceDirty = true;
    setIOEvaluationModelTime(tStart + dtModel);
    clearVmRate();
}
#endif // HAS_CUDA


void Foam::CourtemancheBatched::derivatives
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
