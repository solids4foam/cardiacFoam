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

#include "GaurBatched.H"
#include "Gaur_2021Batch.H"
#include "Gaur_2021Names.H"
#include "batchedRushLarsenEntry.H"

namespace Foam
{
    const ionicModelFamilyInfo& GaurFamilyInfo();
}
#include "addToRunTimeSelectionTable.H"
#include "ionicModelIO.H"
#include "stimulusIO.H"
#include "Pstream.H"
#include <array>

#ifdef HAS_CUDA
#include <cuda_runtime.h>

namespace Foam
{
    void launchGaurBatchKernel
    (
        double t, const double* d_CONSTANTS, const double* d_CELL_CONSTANTS, bool useCellConstants, int N,
        const double* d_STATES, double* d_RATES, double* d_SUPPORT,
        int tissueFlag, bool solveVm, StimulusProtocolPOD stimulus
    );

    void launchGaurFixedVoltageBatchKernel
    (
        double t, const double* d_CONSTANTS, const double* d_CELL_CONSTANTS, bool useCellConstants, int N,
        const double* d_STATES, double* d_RATES, double* d_SUPPORT,
        int tissueFlag, bool solveVm, StimulusProtocolPOD stimulus
    );
    void launchGaurEulerStepKernel
    (
        double* d_STATES, const double* d_RATES, double dt,
        int N, int nStates, bool solveVm, int vmStateI
    );
    void launchGaurRushLarsenStepKernel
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
    void launchGaurScaleIonKernel
    (
        const double* d_SUPPORT, double* d_Im,
        double scale, int N, int IionBase
    );
}

#endif // HAS_CUDA

namespace Foam
{
    defineTypeNameAndDebug(GaurBatched, 0);
    defineTypeNameAndDebug(GaurcompactBatched, 0);
    addToRunTimeSelectionTable
    (
        ionicModel,
        GaurcompactBatched,
        dictionary
    );
}


namespace
{
    const std::array<Foam::batchedRushLarsenEntry, NUM_STATES>
    GaurRushLarsenDispatch = []()
    {
        std::array<Foam::batchedRushLarsenEntry, NUM_STATES> t{};
        t.fill(Foam::rlNone());

        t[I_Na_m]    = Foam::rlScalarAlgAndSupport(AV_tau_m,    AV_m_inf,    Foam::GAUR_BATCH_SUPPORT_tau_m,    Foam::GAUR_BATCH_SUPPORT_gInf_m);
        t[I_Na_h]    = Foam::rlScalarAlgAndSupport(AV_tau_h,    AV_h_inf,    Foam::GAUR_BATCH_SUPPORT_tau_h,    Foam::GAUR_BATCH_SUPPORT_gInf_h);
        t[I_Na_j]    = Foam::rlScalarAlgAndSupport(AV_tau_j,    AV_j_inf,    Foam::GAUR_BATCH_SUPPORT_tau_j,    Foam::GAUR_BATCH_SUPPORT_gInf_j);

        t[INaL_ml]   = Foam::rlScalarAlgAndSupport(AV_tau_ml,   AV_ml_inf,   Foam::GAUR_BATCH_SUPPORT_tau_ml,   Foam::GAUR_BATCH_SUPPORT_gInf_ml);
        t[INaL_hl]   = Foam::rlScalarConstTauAlgInfAndSupport(AC_tau_hl, AV_hl_inf, Foam::GAUR_BATCH_SUPPORT_tau_hl, Foam::GAUR_BATCH_SUPPORT_gInf_hl);

        t[ICaL_d]    = Foam::rlScalarAlgAndSupport(AV_tau_d,    AV_d_inf,    Foam::GAUR_BATCH_SUPPORT_tau_d,    Foam::GAUR_BATCH_SUPPORT_gInf_d);
        t[ICaL_fca]  = Foam::rlScalarAlgAndSupport(AV_tau_fca,  AV_fca_inf,  Foam::GAUR_BATCH_SUPPORT_tau_fca,  Foam::GAUR_BATCH_SUPPORT_gInf_fca);
        t[ICaL_ff]   = Foam::rlScalarAlgAndSupport(AV_tau_ff,   AV_ff_inf,   Foam::GAUR_BATCH_SUPPORT_tau_ff,   Foam::GAUR_BATCH_SUPPORT_gInf_ff);
        t[ICaL_fs]   = Foam::rlScalarAlgAndSupport(AV_tau_fs,   AV_fs_inf,   Foam::GAUR_BATCH_SUPPORT_tau_fs,   Foam::GAUR_BATCH_SUPPORT_gInf_fs);

        t[IKr_xr]    = Foam::rlScalarAlgAndSupport(AV_tau_xr,   AV_xr_inf,   Foam::GAUR_BATCH_SUPPORT_tau_xr,   Foam::GAUR_BATCH_SUPPORT_gInf_xr);

        t[IKs_xs1]   = Foam::rlScalarAlgAndSupport(AV_tau_xs1,  AV_xs1_inf,  Foam::GAUR_BATCH_SUPPORT_tau_xs1,  Foam::GAUR_BATCH_SUPPORT_gInf_xs1);
        t[IKs_xs2]   = Foam::rlScalarAlgAndSupport(AV_tau_xs2,  AV_xs2_inf,  Foam::GAUR_BATCH_SUPPORT_tau_xs2,  Foam::GAUR_BATCH_SUPPORT_gInf_xs2);

        t[CICR_Jrel1] = Foam::rlScalarAlgAndSupport(AV_tau_Jrel1, AV_Jrel1_inf, Foam::GAUR_BATCH_SUPPORT_tau_Jrel1, Foam::GAUR_BATCH_SUPPORT_gInf_Jrel1);
        t[CICR_Jrel2] = Foam::rlScalarAlgAndSupport(AV_tau_Jrel2, AV_Jrel2_inf, Foam::GAUR_BATCH_SUPPORT_tau_Jrel2, Foam::GAUR_BATCH_SUPPORT_gInf_Jrel2);

        return t;
    }();
}


Foam::GaurBatched::GaurBatched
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
        GaurFamilyInfo()
    ),
    stimulusPOD_()
{
    ionicModel::setTissueFromDict();

    setHotPathSupportSize(NUM_GAUR_BATCH_SUPPORT);

    double initialRates[NUM_STATES] = {0.0};
    double initialStates[NUM_STATES] = {0.0};

    GaurinitConsts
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


Foam::GaurcompactBatched::GaurcompactBatched
(
    const dictionary& dict,
    const label num,
    const scalar initialDeltaT,
    const Switch solveVmWithinODESolver
)
:
    GaurBatched(dict, num, initialDeltaT, solveVmWithinODESolver)
{}

Foam::GaurBatched::~GaurBatched() = default;


void Foam::GaurBatched::solveODE
(
    const scalar stepStartTime,
    const scalar deltaT,
    const scalarField& Vm,
    scalarField& Im
)
{
    solveODEImpl(*this, stepStartTime, deltaT, Vm, Im);
}


void Foam::GaurcompactBatched::solveODE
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
Foam::GaurcompactBatched::sharedDevice() const
{
    sharedDeviceKernels kernels;
    const StimulusProtocolPOD stimulus = stimulusIO::toPOD(stimulusProtocol());
    kernels.rates = [this, stimulus](double t, const double*)
    {
        launchGaurBatchKernel
        (
            t, cuda_.d_constants, cuda_.d_cellConstants,
            hasHeterogeneousConstants(), int(nCells()),
            cuda_.d_states, cuda_.d_rates, cuda_.d_support,
            int(tissue()), solveVmWithinODESolver(), stimulus
        );
    };
    kernels.rushLarsenStep = launchGaurRushLarsenStepKernel;
    kernels.current = launchGaurScaleIonKernel;
    kernels.currentScale = 1.0;
    kernels.currentSlot = GAUR_BATCH_SUPPORT_Iion_cm;
    return kernels;
}


void Foam::GaurcompactBatched::solveOnDevice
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
    const int tFlag = static_cast<int>(tissue());

    stimulusPOD_ = stimulusIO::toPOD(stimulusProtocol());

    if (!solveVm)
    {
        for (label cellI = 0; cellI < N; ++cellI)
        {
            state(cellI, cell_v) = vmToState(Vm[cellI]);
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
            ? launchGaurFixedVoltageBatchKernel : launchGaurBatchKernel;
        launch
        (
            tSub, cuda_.d_constants, cuda_.d_cellConstants, hasHeterogeneousConstants(), static_cast<int>(N),
            cuda_.d_states, cuda_.d_rates, cuda_.d_support,
            tFlag, solveVm, stimulusPOD_
        );
        if (useEulerIntegrator())
        {
            launchGaurEulerStepKernel
            (
                cuda_.d_states, cuda_.d_rates,
                static_cast<double>(dtSubstep),
                static_cast<int>(N),
                static_cast<int>(NUM_STATES),
                solveVm,
                static_cast<int>(cell_v)
            );
        }
        else
        {
            const auto rushLarsenStep = [&](const scalar dtStage)
            {
                launchGaurRushLarsenStepKernel
                (
                    cuda_.d_states, cuda_.d_rates, cuda_.d_support,
                    static_cast<double>(dtStage), static_cast<int>(N), static_cast<int>(NUM_STATES), solveVm, static_cast<int>(cell_v)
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
                        (fixedVoltageRushLarsen ? launchGaurFixedVoltageBatchKernel : launchGaurBatchKernel)
                        (
                            tMid, cuda_.d_constants, cuda_.d_cellConstants, hasHeterogeneousConstants(), static_cast<int>(N), cuda_.d_states, cuda_.d_rates, cuda_.d_support, tFlag, solveVm, stimulusPOD_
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
        ? launchGaurFixedVoltageBatchKernel : launchGaurBatchKernel;
    launchEndpoint
    (
        tStart + dtModel, cuda_.d_constants, cuda_.d_cellConstants, hasHeterogeneousConstants(), static_cast<int>(N),
        cuda_.d_states, cuda_.d_rates, cuda_.d_support,
        tFlag, solveVm, stimulusPOD_
    );
    launchGaurScaleIonKernel
    (
        cuda_.d_support, cuda_.d_Im, 1.0,
        static_cast<int>(N),
        static_cast<int>(GAUR_BATCH_SUPPORT_Iion_cm)
    );
    cuda_.downloadIm(Im.data(), static_cast<std::size_t>(N));
    cuda_.deviceDirty = true;
    setIOEvaluationModelTime(tStart + dtModel);
    clearVmRate();
}
#endif // HAS_CUDA


Foam::List<Foam::word> Foam::GaurBatched::supportedTissueTypes() const
{
    return {"myocyte"};
}


Foam::scalarField Foam::GaurBatched::constantsForTissue
(
    const label tissueFlag
) const
{
    scalarField constants(NUM_CONSTANTS, 0.0);
    scalarField rates(NUM_STATES, 0.0);
    scalarField states(NUM_STATES, 0.0);

    // Note: unlike ToRORd_dynCl, Gaur's CellML core (GaurinitConsts) does
    // not branch on tissueFlag at all -- it always returns the same bulk
    // porcine-fitted baseline. All endo/M/epi (or any namedRegions) tissue
    // differentiation for Gaur comes entirely from ionicConstantOverrides,
    // applied below.
    GaurinitConsts
    (
        constants.data(), rates.data(), states.data(), tissueFlag, dict()
    );

    ionicModelIO::applyConstantOverrides
    (
        constants, GaurCONSTANTS_NAMES, NUM_CONSTANTS, dict(), type(),
        tissueFlag
    );

    return constants;
}


Foam::scalarField Foam::GaurBatched::initialStatesForTissue
(
    const label tissueFlag
) const
{
    scalarField constants(NUM_CONSTANTS, 0.0);
    scalarField rates(NUM_STATES, 0.0);
    scalarField states(NUM_STATES, 0.0);

    // See the note in constantsForTissue() above: tissueFlag is unused by
    // GaurinitConsts, so these initial states are identical regardless of
    // tissueFlag.
    GaurinitConsts
    (
        constants.data(), rates.data(), states.data(), tissueFlag, dict()
    );

    return states;
}


void Foam::GaurBatched::evaluateState
(
    const scalar modelTime,
    const scalarUList& stateValues,
    scalarUList& rateValues,
    scalarUList& algebraicValues
) const
{
    GaurcomputeVariables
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


void Foam::GaurBatched::evaluateState
(
    const label cellI,
    const scalar modelTime,
    const scalarUList& stateValues,
    scalarUList& rateValues,
    scalarUList& algebraicValues
) const
{
    scalarField& cellConstants = constants(cellI);
    GaurcomputeVariables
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

Foam::scalar Foam::GaurBatched::ionicCurrentFromHotPathSupport
(
    const scalarUList& supportValues
) const
{
    return supportValues[GAUR_BATCH_SUPPORT_Iion_cm];
}

void Foam::GaurBatched::evaluateHotPathState
(
    const scalar modelTime,
    const scalarUList& stateValues,
    scalarUList& rateValues,
    scalarUList& supportValues
) const
{
    scalarField algebraics(NUM_ALGEBRAIC, 0.0);
    evaluateState(modelTime, stateValues, rateValues, algebraics);

    for (const auto& entry : GaurRushLarsenDispatch)
    {
        projectScalarRushLarsenEntryToSupport
        (
            entry,
            CONSTANTS_,
            algebraics,
            supportValues
        );
    }

    const scalar alpha = algebraics[AV_alpha_aa];
    const scalar beta = algebraics[AV_beta_aa];
    const scalar sum = alpha + beta;
    if (sum > VSMALL && std::isfinite(sum))
    {
        supportValues[GAUR_BATCH_SUPPORT_tau_aa] = 1.0/sum;
        supportValues[GAUR_BATCH_SUPPORT_gInf_aa] = alpha/sum;
    }

    supportValues[GAUR_BATCH_SUPPORT_Iion_cm] = algebraics[Iion_cm];
}


void Foam::GaurBatched::evaluateHotPathState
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

    for (const auto& entry : GaurRushLarsenDispatch)
    {
        projectScalarRushLarsenEntryToSupport
        (
            entry,
            cellConstants,
            algebraics,
            supportValues
        );
    }

    const scalar alpha = algebraics[AV_alpha_aa];
    const scalar beta = algebraics[AV_beta_aa];
    const scalar sum = alpha + beta;
    if (sum > VSMALL && std::isfinite(sum))
    {
        supportValues[GAUR_BATCH_SUPPORT_tau_aa] = 1.0/sum;
        supportValues[GAUR_BATCH_SUPPORT_gInf_aa] = alpha/sum;
    }

    supportValues[GAUR_BATCH_SUPPORT_Iion_cm] = algebraics[Iion_cm];
}

bool Foam::GaurBatched::rushLarsenParametersFromHotPathSupport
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

    if (stateI == ITo_aa)
    {
        tau = supportValues[GAUR_BATCH_SUPPORT_tau_aa];
        steadyState = supportValues[GAUR_BATCH_SUPPORT_gInf_aa];
        return validRushLarsenParameters(tau, steadyState);
    }

    const auto& entry = GaurRushLarsenDispatch[stateI];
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


bool Foam::GaurBatched::rushLarsenParametersFromHotPathSupport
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

    if (stateI == ITo_aa)
    {
        tau = supportValues[GAUR_BATCH_SUPPORT_tau_aa];
        steadyState = supportValues[GAUR_BATCH_SUPPORT_gInf_aa];
        return validRushLarsenParameters(tau, steadyState);
    }

    const auto& entry = GaurRushLarsenDispatch[stateI];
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


void Foam::GaurBatched::derivatives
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
