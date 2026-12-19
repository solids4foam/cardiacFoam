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

#include "ToRORd_dynClBatched.H"
#include "ToRORd_dynCl_2020Batch.H"
#include "ToRORd_dynCl_2020Names.H"
#include "batchedRushLarsenEntry.H"
#include <array>
namespace Foam
{
    const ionicModelFamilyInfo& ToRORd_dynClFamilyInfo();
}
#include "addToRunTimeSelectionTable.H"
#include "ionicModelIO.H"
#include "stimulusIO.H"
#include "Pstream.H"

namespace
{
    const std::array<Foam::batchedRushLarsenEntry, NUM_STATES>
    ToRORd_dynClRushLarsenDispatch = []()
    {
        std::array<Foam::batchedRushLarsenEntry, NUM_STATES> t{};
        t.fill(Foam::rlNone());

        // INa
        t[INa_m]  = Foam::rlScalarAlgAndSupport(AV_tm,  AV_mss,  Foam::TORORD_DYNCL_BATCH_SUPPORT_tau_INa_m,  Foam::TORORD_DYNCL_BATCH_SUPPORT_gInf_INa_m);
        t[INa_h]  = Foam::rlScalarAlgAndSupport(AV_th,  AV_hss,  Foam::TORORD_DYNCL_BATCH_SUPPORT_tau_INa_h,  Foam::TORORD_DYNCL_BATCH_SUPPORT_gInf_INa_h);
        t[INa_j]  = Foam::rlScalarAlgAndSupport(AV_tj,  AV_jss,  Foam::TORORD_DYNCL_BATCH_SUPPORT_tau_INa_j,  Foam::TORORD_DYNCL_BATCH_SUPPORT_gInf_INa_j);
        t[INa_hp] = Foam::rlScalarAlgAndSupport(AV_th,  AV_hssp, Foam::TORORD_DYNCL_BATCH_SUPPORT_tau_INa_hp, Foam::TORORD_DYNCL_BATCH_SUPPORT_gInf_INa_hp);
        t[INa_jp] = Foam::rlScalarAlgAndSupport(AV_tjp, AV_jss,  Foam::TORORD_DYNCL_BATCH_SUPPORT_tau_INa_jp, Foam::TORORD_DYNCL_BATCH_SUPPORT_gInf_INa_jp);

        // INaL
        t[INaL_mL]  = Foam::rlScalarAlgAndSupport(AV_tmL, AV_mLss, Foam::TORORD_DYNCL_BATCH_SUPPORT_tau_INaL_mL,  Foam::TORORD_DYNCL_BATCH_SUPPORT_gInf_INaL_mL);
        t[INaL_hL]  = Foam::rlScalarConstTauAlgInfAndSupport(AC_thL,  AV_hLss,  Foam::TORORD_DYNCL_BATCH_SUPPORT_tau_INaL_hL,  Foam::TORORD_DYNCL_BATCH_SUPPORT_gInf_INaL_hL);
        t[INaL_hLp] = Foam::rlScalarConstTauAlgInfAndSupport(AC_thLp, AV_hLssp, Foam::TORORD_DYNCL_BATCH_SUPPORT_tau_INaL_hLp, Foam::TORORD_DYNCL_BATCH_SUPPORT_gInf_INaL_hLp);

        // Ito
        t[Ito_a]   = Foam::rlScalarAlgAndSupport(AV_ta,   AV_ass,  Foam::TORORD_DYNCL_BATCH_SUPPORT_tau_Ito_a,   Foam::TORORD_DYNCL_BATCH_SUPPORT_gInf_Ito_a);
        t[Ito_iF]  = Foam::rlScalarAlgAndSupport(AV_tiF,  AV_iss,  Foam::TORORD_DYNCL_BATCH_SUPPORT_tau_Ito_iF,  Foam::TORORD_DYNCL_BATCH_SUPPORT_gInf_Ito_iF);
        t[Ito_iS]  = Foam::rlScalarAlgAndSupport(AV_tiS,  AV_iss,  Foam::TORORD_DYNCL_BATCH_SUPPORT_tau_Ito_iS,  Foam::TORORD_DYNCL_BATCH_SUPPORT_gInf_Ito_iS);
        t[Ito_ap]  = Foam::rlScalarAlgAndSupport(AV_ta,   AV_assp, Foam::TORORD_DYNCL_BATCH_SUPPORT_tau_Ito_ap,  Foam::TORORD_DYNCL_BATCH_SUPPORT_gInf_Ito_ap);
        t[Ito_iFp] = Foam::rlScalarAlgAndSupport(AV_tiFp, AV_iss,  Foam::TORORD_DYNCL_BATCH_SUPPORT_tau_Ito_iFp, Foam::TORORD_DYNCL_BATCH_SUPPORT_gInf_Ito_iFp);
        t[Ito_iSp] = Foam::rlScalarAlgAndSupport(AV_tiSp, AV_iss,  Foam::TORORD_DYNCL_BATCH_SUPPORT_tau_Ito_iSp, Foam::TORORD_DYNCL_BATCH_SUPPORT_gInf_Ito_iSp);

        // ICaL voltage- and Ca-dependent gates (Markov nca_* left as Euler)
        t[ICaL_d]     = Foam::rlScalarAlgAndSupport(AV_td,     AV_dss,   Foam::TORORD_DYNCL_BATCH_SUPPORT_tau_ICaL_d,     Foam::TORORD_DYNCL_BATCH_SUPPORT_gInf_ICaL_d);
        t[ICaL_ff]    = Foam::rlScalarAlgAndSupport(AV_tff,    AV_fss,   Foam::TORORD_DYNCL_BATCH_SUPPORT_tau_ICaL_ff,    Foam::TORORD_DYNCL_BATCH_SUPPORT_gInf_ICaL_ff);
        t[ICaL_fs]    = Foam::rlScalarAlgAndSupport(AV_tfs,    AV_fss,   Foam::TORORD_DYNCL_BATCH_SUPPORT_tau_ICaL_fs,    Foam::TORORD_DYNCL_BATCH_SUPPORT_gInf_ICaL_fs);
        t[ICaL_fcaf]  = Foam::rlScalarAlgAndSupport(AV_tfcaf,  AV_fcass, Foam::TORORD_DYNCL_BATCH_SUPPORT_tau_ICaL_fcaf,  Foam::TORORD_DYNCL_BATCH_SUPPORT_gInf_ICaL_fcaf);
        t[ICaL_fcas]  = Foam::rlScalarAlgAndSupport(AV_tfcas,  AV_fcass, Foam::TORORD_DYNCL_BATCH_SUPPORT_tau_ICaL_fcas,  Foam::TORORD_DYNCL_BATCH_SUPPORT_gInf_ICaL_fcas);
        t[ICaL_jca]   = Foam::rlScalarConstTauAlgInfAndSupport(AC_tjca,  AV_jcass, Foam::TORORD_DYNCL_BATCH_SUPPORT_tau_ICaL_jca, Foam::TORORD_DYNCL_BATCH_SUPPORT_gInf_ICaL_jca);
        t[ICaL_ffp]   = Foam::rlScalarAlgAndSupport(AV_tffp,   AV_fss,   Foam::TORORD_DYNCL_BATCH_SUPPORT_tau_ICaL_ffp,   Foam::TORORD_DYNCL_BATCH_SUPPORT_gInf_ICaL_ffp);
        t[ICaL_fcafp] = Foam::rlScalarAlgAndSupport(AV_tfcafp, AV_fcass, Foam::TORORD_DYNCL_BATCH_SUPPORT_tau_ICaL_fcafp, Foam::TORORD_DYNCL_BATCH_SUPPORT_gInf_ICaL_fcafp);

        // IKs
        t[IKs_xs1] = Foam::rlScalarAlgAndSupport(AV_txs1, AV_xs1ss, Foam::TORORD_DYNCL_BATCH_SUPPORT_tau_IKs_xs1, Foam::TORORD_DYNCL_BATCH_SUPPORT_gInf_IKs_xs1);
        t[IKs_xs2] = Foam::rlScalarAlgAndSupport(AV_txs2, AV_xs2ss, Foam::TORORD_DYNCL_BATCH_SUPPORT_tau_IKs_xs2, Foam::TORORD_DYNCL_BATCH_SUPPORT_gInf_IKs_xs2);

        // RyR (HH form, precedent: Trovato ryr_Jrel1/2)
        t[Jrel_np] = Foam::rlScalarAlgAndSupport(AV_tau_rel,  AV_Jrel_inf,  Foam::TORORD_DYNCL_BATCH_SUPPORT_tau_Jrel_np, Foam::TORORD_DYNCL_BATCH_SUPPORT_gInf_Jrel_np);
        t[Jrel_p]  = Foam::rlScalarAlgAndSupport(AV_tau_relp, AV_Jrel_infp, Foam::TORORD_DYNCL_BATCH_SUPPORT_tau_Jrel_p,  Foam::TORORD_DYNCL_BATCH_SUPPORT_gInf_Jrel_p);

        // The IKr Markov states take the exponential update, the rest Euler

        return t;
    }();
}

#ifdef HAS_CUDA
#include <cuda_runtime.h>

namespace Foam
{
    void launchToRORd_dynClBatchKernel
    (
        double t,
        const double* d_CONSTANTS,
        const double* d_CELL_CONSTANTS,
        bool useCellConstants,
        int N,
        const double* d_STATES,
        double* d_RATES,
        double* d_SUPPORT,
        int tissueFlag,
        bool solveVm,
        StimulusProtocolPOD stimulus
    );

    void launchToRORd_dynClFixedVoltageBatchKernel
    (
        double t,
        const double* d_CONSTANTS,
        const double* d_CELL_CONSTANTS,
        bool useCellConstants,
        int N,
        const double* d_STATES,
        double* d_RATES,
        double* d_SUPPORT,
        int tissueFlag,
        bool solveVm,
        StimulusProtocolPOD stimulus
    );

    void launchToRORd_dynClEulerStepKernel
    (
        double* d_STATES,
        const double* d_RATES,
        double dt,
        int N,
        int nStates,
        bool solveVm,
        int vmStateI
    );

    void launchToRORd_dynClRushLarsenStepKernel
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

    void launchToRORd_dynClScaleIonKernel
    (
        const double* d_SUPPORT,
        double* d_Im,
        double scale,
        int N,
        int IionBase
    );
}

#endif // HAS_CUDA


namespace Foam
{
    defineTypeNameAndDebug(ToRORd_dynClBatched, 0);
    defineTypeNameAndDebug(ToRORd_dynClcompactBatched, 0);
    addToRunTimeSelectionTable
    (
        ionicModel,
        ToRORd_dynClcompactBatched,
        dictionary
    );
}


Foam::ToRORd_dynClBatched::ToRORd_dynClBatched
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
        ToRORd_dynClFamilyInfo()
    ),
    stimulusPOD_()
{
    ionicModel::setTissueFromDict();

    setHotPathSupportSize(NUM_TORORD_DYNCL_BATCH_SUPPORT);

    double initialRates[NUM_STATES] = {0.0};
    double initialStates[NUM_STATES] = {0.0};

    ToRORd_dynClinitConsts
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


Foam::ToRORd_dynClcompactBatched::ToRORd_dynClcompactBatched
(
    const dictionary& dict,
    const label num,
    const scalar initialDeltaT,
    const Switch solveVmWithinODESolver
)
:
    ToRORd_dynClBatched(dict, num, initialDeltaT, solveVmWithinODESolver)
{}


Foam::ToRORd_dynClBatched::~ToRORd_dynClBatched() = default;


void Foam::ToRORd_dynClBatched::solveODE
(
    const scalar stepStartTime,
    const scalar deltaT,
    const scalarField& Vm,
    scalarField& Im
)
{
    solveODEImpl(*this, stepStartTime, deltaT, Vm, Im);
}


void Foam::ToRORd_dynClcompactBatched::solveODE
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
Foam::ToRORd_dynClcompactBatched::sharedDevice() const
{
    sharedDeviceKernels kernels;
    const StimulusProtocolPOD stimulus = stimulusIO::toPOD(stimulusProtocol());
    kernels.rates = [this, stimulus](double t, const double*)
    {
        launchToRORd_dynClBatchKernel
        (
            t, cuda_.d_constants, cuda_.d_cellConstants,
            hasHeterogeneousConstants(), int(nCells()),
            cuda_.d_states, cuda_.d_rates, cuda_.d_support,
            int(tissue()), solveVmWithinODESolver(), stimulus
        );
    };
    kernels.rushLarsenStep = launchToRORd_dynClRushLarsenStepKernel;
    kernels.current = launchToRORd_dynClScaleIonKernel;
    kernels.currentScale = 1.0;
    kernels.currentSlot = TORORD_DYNCL_BATCH_SUPPORT_Iion_cm;
    return kernels;
}


void Foam::ToRORd_dynClcompactBatched::solveOnDevice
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
    const bool fixedVoltageRushLarsen =
        canReuseVoltageGateSupport();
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
            state(cellI, V) = vmToState(Vm[cellI]);
        }
    }

    markIODirty();
    setIOEvaluationModelTime(tStart);

    prepareCudaStorage(CONSTANTS_);
    if (useVmExtrapolant)
    {
        cuda_.uploadVmExtrapolant
        (
            vmStateStart.cdata(),
            vmStateRate.cdata(),
            static_cast<std::size_t>(N)
        );
    }
    uploadHeterogeneousConstants(cuda_);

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
            ? launchToRORd_dynClFixedVoltageBatchKernel
            : launchToRORd_dynClBatchKernel;
        launch
        (
            tSub,
            cuda_.d_constants,
            cuda_.d_cellConstants,
            hasHeterogeneousConstants(),
            static_cast<int>(N),
            cuda_.d_states, cuda_.d_rates, cuda_.d_support,
            tFlag, solveVm, stimulusPOD_
        );
        if (useEulerIntegrator())
        {
            launchToRORd_dynClEulerStepKernel
            (
                cuda_.d_states, cuda_.d_rates,
                static_cast<double>(dtSubstep),
                static_cast<int>(N),
                static_cast<int>(NUM_STATES),
                solveVm,
                static_cast<int>(V)
            );
        }
        else
        {
            const auto rushLarsenStep = [&](const scalar dtStage)
            {
                launchToRORd_dynClRushLarsenStepKernel
                (
                    cuda_.d_states, cuda_.d_rates, cuda_.d_support,
                    static_cast<double>(dtStage), static_cast<int>(N), static_cast<int>(NUM_STATES), solveVm, static_cast<int>(V)
                );
            };
            if (useRushLarsen2())
            {
                // Half step, rates at the midpoint, full step from the start state
                rushLarsen2SubstepOnDevice
                (
                    tSub, dtSubstep, tStart, useVmExtrapolant,
                    {{IKr_C1, TORORD_DYNCL_BATCH_SUPPORT_dfdy_IKr_C1}, {IKr_C2, TORORD_DYNCL_BATCH_SUPPORT_dfdy_IKr_C2}, {IKr_C3, TORORD_DYNCL_BATCH_SUPPORT_dfdy_IKr_C3}, {IKr_O, TORORD_DYNCL_BATCH_SUPPORT_dfdy_IKr_O}, {IKr_I, TORORD_DYNCL_BATCH_SUPPORT_dfdy_IKr_I}},
                    [&](const scalar tMid)
                    {
                        (fixedVoltageRushLarsen ? launchToRORd_dynClFixedVoltageBatchKernel : launchToRORd_dynClBatchKernel)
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
        ? launchToRORd_dynClFixedVoltageBatchKernel
        : launchToRORd_dynClBatchKernel;
    launchEndpoint
    (
        tStart + dtModel,
        cuda_.d_constants,
        cuda_.d_cellConstants,
        hasHeterogeneousConstants(),
        static_cast<int>(N),
        cuda_.d_states, cuda_.d_rates, cuda_.d_support,
        tFlag, solveVm, stimulusPOD_
    );
    launchToRORd_dynClScaleIonKernel
    (
        cuda_.d_support, cuda_.d_Im, 1.0,
        static_cast<int>(N),
        static_cast<int>(TORORD_DYNCL_BATCH_SUPPORT_Iion_cm)
    );
    cuda_.downloadIm(Im.data(), static_cast<std::size_t>(N));
    cuda_.deviceDirty = true;
    setIOEvaluationModelTime(tStart + dtModel);
    clearVmRate();
}
#endif // HAS_CUDA


Foam::List<Foam::word> Foam::ToRORd_dynClBatched::supportedTissueTypes() const
{
    return {"endocardialCells", "mCells", "epicardialCells"};
}


Foam::scalarField Foam::ToRORd_dynClBatched::constantsForTissue
(
    const label tissueFlag
) const
{
    scalarField constants(NUM_CONSTANTS, 0.0);
    scalarField rates(NUM_STATES, 0.0);
    scalarField states(NUM_STATES, 0.0);

    ToRORd_dynClinitConsts
    (
        constants.data(),
        rates.data(),
        states.data(),
        tissueFlag,
        dict()
    );

    ionicModelIO::applyConstantOverrides
    (
        constants,
        ToRORd_dynClCONSTANTS_NAMES,
        NUM_CONSTANTS,
        dict(),
        type(),
        tissueFlag
    );

    return constants;
}


void Foam::ToRORd_dynClBatched::evaluateState
(
    const scalar modelTime,
    const scalarUList& stateValues,
    scalarUList& rateValues,
    scalarUList& algebraicValues
) const
{
    ToRORd_dynClcomputeVariables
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


void Foam::ToRORd_dynClBatched::evaluateState
(
    const label cellI,
    const scalar modelTime,
    const scalarUList& stateValues,
    scalarUList& rateValues,
    scalarUList& algebraicValues
) const
{
    scalarField& cellConstants = constants(cellI);

    ToRORd_dynClcomputeVariables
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


namespace
{
    //- Write the IKr self-derivatives into the hot-path support
    void writeToRORdIKrChainDerivatives
    (
        const double* constants,
        const Foam::scalarField& algebraics,
        Foam::scalarUList& supportValues
    )
    {
        using namespace Foam;

        const ToRORdIKrChainDerivatives dfdy =
            ToRORdIKrChainSelfDerivatives
            (
                constants,
                ToRORdIKrRates
                {
                    algebraics[AV_alpha],
                    algebraics[AV_beta],
                    algebraics[AV_alpha_2],
                    algebraics[AV_beta_2],
                    algebraics[AV_alpha_i],
                    algebraics[AV_beta_i],
                    algebraics[AV_alpha_C2ToI],
                    algebraics[AV_beta_ItoC2]
                }
            );

        supportValues[TORORD_DYNCL_BATCH_SUPPORT_dfdy_IKr_C1] = dfdy.C1;
        supportValues[TORORD_DYNCL_BATCH_SUPPORT_dfdy_IKr_C2] = dfdy.C2;
        supportValues[TORORD_DYNCL_BATCH_SUPPORT_dfdy_IKr_C3] = dfdy.C3;
        supportValues[TORORD_DYNCL_BATCH_SUPPORT_dfdy_IKr_O] = dfdy.O;
        supportValues[TORORD_DYNCL_BATCH_SUPPORT_dfdy_IKr_I] = dfdy.I;
    }
}


Foam::scalar Foam::ToRORd_dynClBatched::ionicCurrentFromHotPathSupport
(
    const scalarUList& supportValues
) const
{
    return supportValues[Foam::TORORD_DYNCL_BATCH_SUPPORT_Iion_cm];
}


void Foam::ToRORd_dynClBatched::evaluateHotPathState
(
    const scalar modelTime,
    const scalarUList& stateValues,
    scalarUList& rateValues,
    scalarUList& supportValues
) const
{
    scalarField algebraics(NUM_ALGEBRAIC, 0.0);
    evaluateState(modelTime, stateValues, rateValues, algebraics);

    for (label stateI = 0; stateI < NUM_STATES; ++stateI)
    {
        projectScalarRushLarsenEntryToSupport
        (
            ToRORd_dynClRushLarsenDispatch[stateI],
            CONSTANTS_,
            algebraics,
            supportValues
        );
    }
    supportValues[Foam::TORORD_DYNCL_BATCH_SUPPORT_Iion_cm] =
        algebraics[Iion_cm];
    writeToRORdIKrChainDerivatives(CONSTANTS_.cdata(), algebraics, supportValues);
}


void Foam::ToRORd_dynClBatched::evaluateHotPathState
(
    const label cellI,
    const scalar modelTime,
    const scalarUList& stateValues,
    scalarUList& rateValues,
    scalarUList& supportValues
) const
{
    scalarField& cellConstants = constants(cellI);
    const StimulusProtocolPOD stimulus =
        stimulusIO::toPOD(stimulusProtocol());

    ToRORd_dynClComputeVariablesBatch
    (
        modelTime,
        cellConstants.data(),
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


void Foam::ToRORd_dynClBatched::derivatives
(
    const scalar t,
    const scalarField& y,
    scalarField& dydt
) const
{
    scalarField algebraics(NUM_ALGEBRAIC, 0.0);
    evaluateState(t, y, dydt, algebraics);
}




bool Foam::ToRORd_dynClBatched::selfDerivativeFromHotPathSupport
(
    const label stateI,
    const scalarUList& supportValues,
    scalar& selfDerivative
) const
{
    switch (stateI)
    {
        case IKr_C1:
            selfDerivative =
                supportValues[TORORD_DYNCL_BATCH_SUPPORT_dfdy_IKr_C1];
            return true;
        case IKr_C2:
            selfDerivative =
                supportValues[TORORD_DYNCL_BATCH_SUPPORT_dfdy_IKr_C2];
            return true;
        case IKr_C3:
            selfDerivative =
                supportValues[TORORD_DYNCL_BATCH_SUPPORT_dfdy_IKr_C3];
            return true;
        case IKr_O:
            selfDerivative =
                supportValues[TORORD_DYNCL_BATCH_SUPPORT_dfdy_IKr_O];
            return true;
        case IKr_I:
            selfDerivative =
                supportValues[TORORD_DYNCL_BATCH_SUPPORT_dfdy_IKr_I];
            return true;
        default:
            return false;
    }
}


bool Foam::ToRORd_dynClBatched::rushLarsenParametersFromHotPathSupport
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

    return resolveSupportRushLarsenEntry
    (
        ToRORd_dynClRushLarsenDispatch[stateI],
        CONSTANTS_,
        supportValues,
        VSMALL,
        steadyState,
        tau
    );
}


bool Foam::ToRORd_dynClBatched::rushLarsenParametersFromHotPathSupport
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
    if (stateI < 0 || stateI >= NUM_STATES) return false;

    return resolveSupportRushLarsenEntry
    (
        ToRORd_dynClRushLarsenDispatch[stateI],
        constants(cellI),
        supportValues,
        VSMALL,
        steadyState,
        tau
    );
}


// ************************************************************************* //
