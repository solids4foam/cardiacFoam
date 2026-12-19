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
#include "TWorld_2025Batch.H"
#include "TWorld_2025.H"
#include "batchedRushLarsenEntry.H"
#include <array>
#include <memory>
// Direct isolated wmake builds identify OpenCFD releases by OPENFOAM=YYMM
// even when the top-level build has not supplied OPENFOAM_COM.
#if defined(OPENFOAM_COM) || (defined(OPENFOAM) && OPENFOAM >= 1706)
#define CARDIAC_TWORLD_PHASE_PROFILING
#include "profilingTrigger.H"
#endif

namespace Foam
{
    const ionicModelFamilyInfo& TWorldFamilyInfo();
}

#include "addToRunTimeSelectionTable.H"
#include "ionicModelIO.H"
#include "stimulusIO.H"
#include "Pstream.H"

namespace
{
    // These are host elapsed scopes, not CUDA kernel duration measurements.
    // Blocking copies include outstanding device work and MPI/MPS contention.
    class TWorldCudaPhase
    {
#ifdef CARDIAC_TWORLD_PHASE_PROFILING
        std::unique_ptr<Foam::profilingTrigger> trigger_;
#endif
    public:
        TWorldCudaPhase(bool enabled, const char* name)
        {
#ifdef CARDIAC_TWORLD_PHASE_PROFILING
            if (enabled) trigger_.reset(new Foam::profilingTrigger(name));
#else
            (void)enabled; (void)name;
#endif
        }
        void stop()
        {
#ifdef CARDIAC_TWORLD_PHASE_PROFILING
            trigger_.reset();
#endif
        }
    };

    const std::array<Foam::batchedRushLarsenEntry, NUM_STATES>
    TWorldRushLarsenDispatch = []()
    {
        std::array<Foam::batchedRushLarsenEntry, NUM_STATES> t{};
        t.fill(Foam::rlNone());

        // CaMK fractions (constant tau)
        t[camk_f_ICaL] = Foam::rlScalarConstTauAlgInfAndSupport(AC_tau_cal, AV_CaMK_Phos_ss_ICaL, Foam::TWORLD_BATCH_SUPPORT_tau_camk_ICaL, Foam::TWORLD_BATCH_SUPPORT_gInf_camk_ICaL);
        t[camk_f_PLB]  = Foam::rlScalarConstTauAlgInfAndSupport(AC_tau_plb, AV_CaMK_Phos_ss_PLB,   Foam::TWORLD_BATCH_SUPPORT_tau_camk_PLB,  Foam::TWORLD_BATCH_SUPPORT_gInf_camk_PLB);
        t[camk_f_RyR]  = Foam::rlScalarConstTauAlgInfAndSupport(AC_tau_ryr, AV_CaMK_Phos_ss_RyR,   Foam::TWORLD_BATCH_SUPPORT_tau_camk_RyR,  Foam::TWORLD_BATCH_SUPPORT_gInf_camk_RyR);

        // INa
        t[m]    = Foam::rlScalarAlgAndSupport(AV_tm,  AV_mss,    Foam::TWORLD_BATCH_SUPPORT_tau_m,    Foam::TWORLD_BATCH_SUPPORT_gInf_m);
        t[m_P]  = Foam::rlScalarAlgAndSupport(AV_tm,  AV_mss_P,  Foam::TWORLD_BATCH_SUPPORT_tau_m_P,  Foam::TWORLD_BATCH_SUPPORT_gInf_m_P);
        t[h]    = Foam::rlScalarAlgAndSupport(AV_th,  AV_hss,    Foam::TWORLD_BATCH_SUPPORT_tau_h,    Foam::TWORLD_BATCH_SUPPORT_gInf_h);
        t[h_P]  = Foam::rlScalarAlgAndSupport(AV_th,  AV_hss_P,  Foam::TWORLD_BATCH_SUPPORT_tau_h_P,  Foam::TWORLD_BATCH_SUPPORT_gInf_h_P);
        t[hp]   = Foam::rlScalarAlgAndSupport(AV_th,  AV_hssp,   Foam::TWORLD_BATCH_SUPPORT_tau_hp,   Foam::TWORLD_BATCH_SUPPORT_gInf_hp);
        t[hp_P] = Foam::rlScalarAlgAndSupport(AV_th,  AV_hssp_P, Foam::TWORLD_BATCH_SUPPORT_tau_hp_P, Foam::TWORLD_BATCH_SUPPORT_gInf_hp_P);
        t[j]    = Foam::rlScalarAlgAndSupport(AV_tj,  AV_jss,    Foam::TWORLD_BATCH_SUPPORT_tau_j,    Foam::TWORLD_BATCH_SUPPORT_gInf_j);
        t[j_P]  = Foam::rlScalarAlgAndSupport(AV_tj,  AV_jss_P,  Foam::TWORLD_BATCH_SUPPORT_tau_j_P,  Foam::TWORLD_BATCH_SUPPORT_gInf_j_P);
        t[jp]   = Foam::rlScalarAlgAndSupport(AV_tjp, AV_jss,    Foam::TWORLD_BATCH_SUPPORT_tau_jp,   Foam::TWORLD_BATCH_SUPPORT_gInf_jp);
        t[jp_P] = Foam::rlScalarAlgAndSupport(AV_tjp, AV_jssp_P, Foam::TWORLD_BATCH_SUPPORT_tau_jp_P, Foam::TWORLD_BATCH_SUPPORT_gInf_jp_P);

        // INaL
        t[mL]  = Foam::rlScalarAlgAndSupport(AV_tmL, AV_mLss,  Foam::TWORLD_BATCH_SUPPORT_tau_mL,  Foam::TWORLD_BATCH_SUPPORT_gInf_mL);
        t[hL]  = Foam::rlScalarConstTauAlgInfAndSupport(AC_thL,  AV_hLss,  Foam::TWORLD_BATCH_SUPPORT_tau_hL,  Foam::TWORLD_BATCH_SUPPORT_gInf_hL);
        t[hLp] = Foam::rlScalarConstTauAlgInfAndSupport(AC_thLp, AV_hLssp, Foam::TWORLD_BATCH_SUPPORT_tau_hLp, Foam::TWORLD_BATCH_SUPPORT_gInf_hLp);

        // ICaL standard
        t[d]     = Foam::rlScalarAlgAndSupport(AV_td,     AV_dss,   Foam::TWORLD_BATCH_SUPPORT_tau_d,     Foam::TWORLD_BATCH_SUPPORT_gInf_d);
        t[ff]    = Foam::rlScalarAlgAndSupport(AV_tff,    AV_fss,   Foam::TWORLD_BATCH_SUPPORT_tau_ff,    Foam::TWORLD_BATCH_SUPPORT_gInf_ff);
        t[fs]    = Foam::rlScalarAlgAndSupport(AV_tfs,    AV_fss,   Foam::TWORLD_BATCH_SUPPORT_tau_fs,    Foam::TWORLD_BATCH_SUPPORT_gInf_fs);
        t[fcaf]  = Foam::rlScalarAlgAndSupport(AV_tfcaf,  AV_fcass, Foam::TWORLD_BATCH_SUPPORT_tau_fcaf,  Foam::TWORLD_BATCH_SUPPORT_gInf_fcaf);
        t[fcas]  = Foam::rlScalarAlgAndSupport(AV_tfcas,  AV_fcass, Foam::TWORLD_BATCH_SUPPORT_tau_fcas,  Foam::TWORLD_BATCH_SUPPORT_gInf_fcas);
        t[jca]   = Foam::rlScalarConstTauAlgInfAndSupport(AC_tjca,  AV_jcass, Foam::TWORLD_BATCH_SUPPORT_tau_jca,   Foam::TWORLD_BATCH_SUPPORT_gInf_jca);
        t[ffp]   = Foam::rlScalarAlgAndSupport(AV_tffp,   AV_fss,   Foam::TWORLD_BATCH_SUPPORT_tau_ffp,   Foam::TWORLD_BATCH_SUPPORT_gInf_ffp);
        t[fcafp] = Foam::rlScalarAlgAndSupport(AV_tfcafp, AV_fcass, Foam::TWORLD_BATCH_SUPPORT_tau_fcafp, Foam::TWORLD_BATCH_SUPPORT_gInf_fcafp);

        // ICaL PKA/BP variants
        t[d_P]    = Foam::rlScalarAlgAndSupport(AV_td,    AV_dPss,    Foam::TWORLD_BATCH_SUPPORT_tau_d_P,    Foam::TWORLD_BATCH_SUPPORT_gInf_d_P);
        t[ff_P]   = Foam::rlScalarAlgAndSupport(AV_tff,   AV_fss_P,   Foam::TWORLD_BATCH_SUPPORT_tau_ff_P,   Foam::TWORLD_BATCH_SUPPORT_gInf_ff_P);
        t[fs_P]   = Foam::rlScalarAlgAndSupport(AV_tfs,   AV_fss_P,   Foam::TWORLD_BATCH_SUPPORT_tau_fs_P,   Foam::TWORLD_BATCH_SUPPORT_gInf_fs_P);
        t[fcaf_P] = Foam::rlScalarAlgAndSupport(AV_tfcaf, AV_fcass_P, Foam::TWORLD_BATCH_SUPPORT_tau_fcaf_P, Foam::TWORLD_BATCH_SUPPORT_gInf_fcaf_P);
        t[fcas_P] = Foam::rlScalarAlgAndSupport(AV_tfcas, AV_fcass_P, Foam::TWORLD_BATCH_SUPPORT_tau_fcas_P, Foam::TWORLD_BATCH_SUPPORT_gInf_fcas_P);
        t[fBPf]   = Foam::rlScalarAlgAndSupport(AV_tffp,  AV_fBPss,   Foam::TWORLD_BATCH_SUPPORT_tau_fBPf,   Foam::TWORLD_BATCH_SUPPORT_gInf_fBPf);
        t[fcaBPf] = Foam::rlScalarAlgAndSupport(AV_tfcafp,AV_fcaBPss, Foam::TWORLD_BATCH_SUPPORT_tau_fcaBPf, Foam::TWORLD_BATCH_SUPPORT_gInf_fcaBPf);

        // Ito
        t[xtos]   = Foam::rlScalarAlgAndSupport(AV_tauxtos,   AV_xtoss,   Foam::TWORLD_BATCH_SUPPORT_tau_xtos,   Foam::TWORLD_BATCH_SUPPORT_gInf_xtos);
        t[xtos_p] = Foam::rlScalarAlgAndSupport(AV_tauxtos,   AV_xtoss_p, Foam::TWORLD_BATCH_SUPPORT_tau_xtos_p, Foam::TWORLD_BATCH_SUPPORT_gInf_xtos_p);
        t[xtof]   = Foam::rlScalarAlgAndSupport(AV_tauxtof,   AV_xtoss,   Foam::TWORLD_BATCH_SUPPORT_tau_xtof,   Foam::TWORLD_BATCH_SUPPORT_gInf_xtof);
        t[xtof_p] = Foam::rlScalarAlgAndSupport(AV_tauxtof,   AV_xtoss_p, Foam::TWORLD_BATCH_SUPPORT_tau_xtof_p, Foam::TWORLD_BATCH_SUPPORT_gInf_xtof_p);
        t[ytos]   = Foam::rlScalarAlgAndSupport(AV_tauytos,   AV_ytoss,   Foam::TWORLD_BATCH_SUPPORT_tau_ytos,   Foam::TWORLD_BATCH_SUPPORT_gInf_ytos);
        t[ytos_p] = Foam::rlScalarAlgAndSupport(AV_tauytos_p, AV_ytoss,   Foam::TWORLD_BATCH_SUPPORT_tau_ytos_p, Foam::TWORLD_BATCH_SUPPORT_gInf_ytos_p);
        t[ytof]   = Foam::rlScalarAlgAndSupport(AV_tauytof,   AV_ytoss,   Foam::TWORLD_BATCH_SUPPORT_tau_ytof,   Foam::TWORLD_BATCH_SUPPORT_gInf_ytof);
        t[ytof_p] = Foam::rlScalarAlgAndSupport(AV_tauytof_p, AV_ytoss,   Foam::TWORLD_BATCH_SUPPORT_tau_ytof_p, Foam::TWORLD_BATCH_SUPPORT_gInf_ytof_p);

        // IKs
        t[xs_junc] = Foam::rlScalarAlgAndSupport(AV_tauxs_junc, AV_xsss_junc, Foam::TWORLD_BATCH_SUPPORT_tau_xs_junc, Foam::TWORLD_BATCH_SUPPORT_gInf_xs_junc);
        t[xs_sl]   = Foam::rlScalarAlgAndSupport(AV_tauxs_sl,   AV_xsss_sl,   Foam::TWORLD_BATCH_SUPPORT_tau_xs_sl,   Foam::TWORLD_BATCH_SUPPORT_gInf_xs_sl);

        // Jrel ICaL-dependent
        t[jrel_icaldep_act] = Foam::rlScalarAlgAndSupport(AV_tau_rel, AV_Jrel_inf,        Foam::TWORLD_BATCH_SUPPORT_tau_jrel_act, Foam::TWORLD_BATCH_SUPPORT_gInf_jrel_act);
        t[jrel_icaldep_f1]  = Foam::rlScalarConstTauAlgInfAndSupport(AC_tauInact,  AV_Jrel_inact_inf,  Foam::TWORLD_BATCH_SUPPORT_tau_jrel_f1,  Foam::TWORLD_BATCH_SUPPORT_gInf_jrel_f1);
        t[jrel_icaldep_f2]  = Foam::rlScalarConstTauAlgInfAndSupport(AC_tauInact2, AV_Jrel_inact_inf2, Foam::TWORLD_BATCH_SUPPORT_tau_jrel_f2,  Foam::TWORLD_BATCH_SUPPORT_gInf_jrel_f2);

        return t;
    }();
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
    if (batch.pointMap)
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
                        TWorldRushLarsenDispatch[j], constants(batch.first+k).cdata(),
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
        const auto& entry = TWorldRushLarsenDispatch[i];
        projectScalarRushLarsenEntryToSupport(entry, constants, algebraic, support);
        if (!resolveSupportRushLarsenEntry
            (entry, constants, support, VSMALL, gates[i].steady, gates[i].tau))
        {
            gates[i].tau = 0;
        }
    }
}

#ifdef HAS_CUDA
#include <cuda_runtime.h>

namespace Foam
{
    void launchTWorldBatchKernel
    (
        double t,
        const double* d_CONSTANTS,
        const double* d_CELL_CONSTANTS,
        bool useCellConstants,
        int N,
        double* d_STATES,
        double* d_RATES,
        double* d_SUPPORT,
        int tissueFlag,
        bool solveVm,
        StimulusProtocolPOD stimulus
    );
    void launchTWorldEulerRhsKernel
    (
        double t,
        const double* d_CONSTANTS,
        const double* d_CELL_CONSTANTS,
        bool useCellConstants,
        int N,
        double* d_STATES,
        double* d_RATES,
        double* d_SUPPORT,
        int tissueFlag,
        bool solveVm,
        StimulusProtocolPOD stimulus
    );

    void launchTWorldFixedVoltageBatchKernel
    (
        double, const double*, const double*, bool, int,
        double*, double*, double*, int, bool, StimulusProtocolPOD
    );

    void launchTWorldFixedVoltageRushLarsenKernel
    (
        double, double, const double*, const double*, bool, int,
        double*, double*, double*, bool, StimulusProtocolPOD
    );

    void launchTWorldFixedVoltageCurrentKernel
    (
        double, double, const double*, const double*, bool, int,
        double*, double*, double*, double*, bool, bool, StimulusProtocolPOD
    );

    void launchTWorldFusedEulerKernel
    (
        double, double, const double*, const double*, bool, int,
        double*, double*, double*, double*, bool, bool, StimulusProtocolPOD
    );

    void launchTWorldEulerStepKernel
    (
        double* d_STATES,
        const double* d_RATES,
        double dt,
        int N,
        int nStates,
        bool solveVm,
        int vmStateI
    );

    void launchTWorldFusedRushLarsenKernel
    (
        double t, double dt, const double* constants, const double* cellConstants,
        bool useCellConstants, int N, double* states, double* rates,
        double* support, bool solveVm, StimulusProtocolPOD stimulus
    );

    void launchTWorldRushLarsenStepKernel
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

    void launchTWorldScaleIonKernel
    (
        const double* d_SUPPORT,
        double* d_Im,
        double scale,
        int N,
        int IionSlot
    );

    void launchTWorldCoupledBatchKernel
    (
        double, const double*, const double*, bool, int,
        double*, double*, double*, bool, StimulusProtocolPOD, const double*
    );
}

Foam::configuredBatchedIonicModel::sharedDeviceKernels
Foam::TWorldBatched::sharedDevice() const
{
    sharedDeviceKernels kernels;
    const StimulusProtocolPOD stimulus = stimulusIO::toPOD(stimulusProtocol());
    kernels.rates = [this, stimulus](double t, const double* bindingRates)
    {
        launchTWorldCoupledBatchKernel
        (
            t, cuda_.d_constants, cuda_.d_cellConstants,
            hasHeterogeneousConstants(), int(nCells()),
            cuda_.d_states, cuda_.d_rates, cuda_.d_support,
            solveVmWithinODESolver(), stimulus, bindingRates
        );
    };
    kernels.rushLarsenStep = launchTWorldRushLarsenStepKernel;
    kernels.current = launchTWorldScaleIonKernel;
    kernels.currentScale = 1.0;
    kernels.currentSlot = TWORLD_BATCH_SUPPORT_Iion_cm;
    return kernels;
}

#endif // HAS_CUDA


namespace Foam
{
    defineTypeNameAndDebug(TWorldBatched, 0);
    defineTypeNameAndDebug(TWorldcompactBatched, 0);
    addToRunTimeSelectionTable
    (
        ionicModel,
        TWorldcompactBatched,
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
        TWorldFamilyInfo()
    ),
    stimulusPOD_()
#ifdef HAS_CUDA
  , useRushLarsenFusion_(dict.lookupOrDefault<Switch>("batchedRushLarsenFusion", false))
  , profileCudaPhases_(dict.lookupOrDefault<Switch>("batchedCudaDetailedProfiling", false))
#endif
{
    ionicModel::setTissueFromDict();
    ionicModel::setSexFromDict();

    setHotPathSupportSize(NUM_TWORLD_BATCH_SUPPORT);

    double initialRates[NUM_STATES] = {0.0};
    double initialStates[NUM_STATES] = {0.0};

    TWorldinitConsts
    (
        CONSTANTS_.data(),
        initialRates,
        initialStates,
        tissue(),
        sex(),
        dict
    );

    applyIonicConstantOverrides();

    for (label cellI = 0; cellI < nCells(); ++cellI)
    {
        for (label stateI = 0; stateI < NUM_STATES; ++stateI)
        {
            state(cellI, stateI) = initialStates[stateI];
            rate(cellI, stateI)  = initialRates[stateI];
        }
    }

    configurePersistentAlgebraics();
    syncAllToIO();

    if (!utilitiesMode())
    {
        setStimulusProtocolFromDict(dict);
    }
}


Foam::TWorldcompactBatched::TWorldcompactBatched
(
    const dictionary& dict,
    const label num,
    const scalar initialDeltaT,
    const Switch solveVmWithinODESolver
)
:
    TWorldBatched(dict, num, initialDeltaT, solveVmWithinODESolver)
{}


Foam::TWorldBatched::~TWorldBatched() = default;


void Foam::TWorldBatched::prepareIOAccess
(
    const wordList& requestedNames,
    const bool needsAlgebraics
) const
{
#ifdef HAS_CUDA
    if (useDevice_ && cuda_.deviceDirty)
    {
        TWorldCudaPhase readback(profileCudaPhases_, "cardiac::ionic.cuda.stateAndSupportReadback");
        synchronizeCudaStatesAndSupport();
    }
#endif
    configuredBatchedIonicModel::prepareIOAccess(requestedNames, needsAlgebraics);
}


void Foam::TWorldBatched::solveODE
(
    const scalar stepStartTime,
    const scalar deltaT,
    const scalarField& Vm,
    scalarField& Im
)
{
    solveODEImpl(*this, stepStartTime, deltaT, Vm, Im);
}


void Foam::TWorldcompactBatched::solveODE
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
void Foam::TWorldcompactBatched::solveOnDevice
(
    const scalar stepStartTime,
    const scalar deltaT,
    const scalarField& Vm,
    scalarField& Im
)
{
    TWorldCudaPhase hostPrepare(profileCudaPhases_, "cardiac::ionic.cuda.hostPrepare");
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
    const int tFlag = static_cast<int>(tissue());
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

    stimulusPOD_ = stimulusIO::toPOD(stimulusProtocol());

    if (!solveVm)
    {
        for (label cellI = 0; cellI < N; ++cellI)
        {
            state(cellI, v) = vmToState(Vm[cellI]);
        }
    }

    markIODirty();
    setIOEvaluationModelTime(tStart);

    hostPrepare.stop();
    TWorldCudaPhase constantsUpload(profileCudaPhases_, "cardiac::ionic.cuda.allocateAndConstants");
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

    constantsUpload.stop();
    TWorldCudaPhase stateUpload(profileCudaPhases_, "cardiac::ionic.cuda.stateUpload");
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

    stateUpload.stop();
    // Submission timing excludes asynchronous kernel execution; use a CUDA trace
    // for kernel durations. The final blocking download waits for completion.
    TWorldCudaPhase submit(profileCudaPhases_, "cardiac::ionic.cuda.submit");
    for (label sub = 0; sub < nSub; ++sub)
    {
        const scalar tSub = tStart + scalar(sub)*dtSubstep;
        if (useVmExtrapolant)
        {
            TWorldCudaPhase predict(profileCudaPhases_, "cardiac::ionic.cuda.voltagePredictSubmit");
            cuda_.applyVmExtrapolant
            (
                static_cast<double>(tSub),
                static_cast<double>(tStart),
                static_cast<std::size_t>(voltageStateIndex()),
                static_cast<std::size_t>(N)
            );
        }
        if (useEulerIntegrator())
        {
            TWorldCudaPhase fused(profileCudaPhases_, "cardiac::ionic.cuda.fusedEulerSubmit");
            launchTWorldFusedEulerKernel
            (
                tSub, static_cast<double>(dtSubstep),
                cuda_.d_constants, cuda_.d_cellConstants,
                hasHeterogeneousConstants(), static_cast<int>(N),
                cuda_.d_states, cuda_.d_rates, cuda_.d_support, cuda_.d_Im,
                true, solveVm, stimulusPOD_
            );
        }
        else if (useRushLarsenFusion_ && !useRushLarsen2())
        {
            TWorldCudaPhase fused(profileCudaPhases_, "cardiac::ionic.cuda.fusedRushLarsenSubmit");
            const auto launch = fixedVoltageRushLarsen && sub > 0
                ? launchTWorldFixedVoltageRushLarsenKernel
                : launchTWorldFusedRushLarsenKernel;
            launch
            (
                tSub, static_cast<double>(dtSubstep),
                cuda_.d_constants, cuda_.d_cellConstants,
                hasHeterogeneousConstants(), static_cast<int>(N),
                cuda_.d_states, cuda_.d_rates, cuda_.d_support,
                solveVm, stimulusPOD_
            );
        }
        else
        {
            TWorldCudaPhase rhs(profileCudaPhases_, "cardiac::ionic.cuda.rhsSubmit");
            const auto launch = fixedVoltageRushLarsen && sub > 0
                ? launchTWorldFixedVoltageBatchKernel
                : launchTWorldBatchKernel;
            launch
            (
                tSub, cuda_.d_constants, cuda_.d_cellConstants,
                hasHeterogeneousConstants(), static_cast<int>(N),
                cuda_.d_states, cuda_.d_rates, cuda_.d_support,
                tFlag, solveVm, stimulusPOD_
            );
            rhs.stop();
            TWorldCudaPhase advance(profileCudaPhases_, "cardiac::ionic.cuda.rushLarsenStepSubmit");
            const auto rushLarsenStep = [&](const scalar dtStage)
            {
                launchTWorldRushLarsenStepKernel
                (
                    cuda_.d_states, cuda_.d_rates, cuda_.d_support,
                    static_cast<double>(dtStage), static_cast<int>(N), static_cast<int>(NUM_STATES), solveVm, static_cast<int>(v)
                );
            };
            if (useRushLarsen2())
            {
                // Half step, rates at the midpoint, full step from the start state
                rushLarsen2SubstepOnDevice
                (
                    tSub, dtSubstep, tStart, useVmExtrapolant,
                    {{caj, TWORLD_BATCH_SUPPORT_dfdy_caj}, {casl, TWORLD_BATCH_SUPPORT_dfdy_casl}, {casr, TWORLD_BATCH_SUPPORT_dfdy_casr}, {buffers_Csqn, TWORLD_BATCH_SUPPORT_dfdy_buffers_Csqn}, {C0, TWORLD_BATCH_SUPPORT_dfdy_C0}, {C1, TWORLD_BATCH_SUPPORT_dfdy_C1}, {C2, TWORLD_BATCH_SUPPORT_dfdy_C2}, {::O, TWORLD_BATCH_SUPPORT_dfdy_O}, {::I, TWORLD_BATCH_SUPPORT_dfdy_I}},
                    [&](const scalar tMid)
                    {
                        (fixedVoltageRushLarsen ? launchTWorldFixedVoltageBatchKernel : launchTWorldBatchKernel)
                        (
                            tMid, cuda_.d_constants, cuda_.d_cellConstants, hasHeterogeneousConstants(), static_cast<int>(N), cuda_.d_states, cuda_.d_rates, cuda_.d_support, tFlag, solveVm, stimulusPOD_
                        );
                    },
                    rushLarsenStep,
                    {
                        {casr, buffers_Csqn, TWORLD_BATCH_SUPPORT_dfdy_casr_buffers_Csqn},
                        {buffers_Csqn, casr, TWORLD_BATCH_SUPPORT_dfdy_buffers_Csqn_casr}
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
    TWorldCudaPhase finalCurrent(profileCudaPhases_, "cardiac::ionic.cuda.finalCurrentSubmit");
    if (useEulerIntegrator() || useRushLarsenFusion_)
    {
        const auto launch = fixedVoltageRushLarsen
            ? launchTWorldFixedVoltageCurrentKernel
            : launchTWorldFusedEulerKernel;
        launch
        (
            tStart + dtModel, 0.0, cuda_.d_constants, cuda_.d_cellConstants,
            hasHeterogeneousConstants(), static_cast<int>(N),
            cuda_.d_states, cuda_.d_rates, cuda_.d_support, cuda_.d_Im,
            false, solveVm, stimulusPOD_
        );
    }
    else
    {
        const auto launch = fixedVoltageRushLarsen
            ? launchTWorldFixedVoltageBatchKernel
            : launchTWorldBatchKernel;
        launch
        (
            tStart + dtModel,
            cuda_.d_constants,
            cuda_.d_cellConstants,
            hasHeterogeneousConstants(),
            static_cast<int>(N),
            cuda_.d_states, cuda_.d_rates, cuda_.d_support,
            tFlag, solveVm, stimulusPOD_
        );
        launchTWorldScaleIonKernel
        (
            cuda_.d_support, cuda_.d_Im, 1.0,
            static_cast<int>(N),
            static_cast<int>(TWORLD_BATCH_SUPPORT_Iion_cm)
        );
    }
    finalCurrent.stop();
    submit.stop();
    TWorldCudaPhase download(profileCudaPhases_, "cardiac::ionic.cuda.waitAndCurrentDownload");
    cuda_.downloadIm(Im.data(), static_cast<std::size_t>(N));
    cuda_.deviceDirty = true;
    setIOEvaluationModelTime(tStart + dtModel);
    clearVmRate();
}
#endif // HAS_CUDA


Foam::List<Foam::word> Foam::TWorldBatched::supportedTissueTypes() const
{
    return {"epicardialCells", "mCells", "endocardialCells"};
}

Foam::List<Foam::word> Foam::TWorldBatched::supportedSexTypes() const
{
    return {"neutral", "male", "female"};
}


Foam::scalarField Foam::TWorldBatched::constantsForTissue
(
    const label tissueFlag
) const
{
    scalarField constants(NUM_CONSTANTS, 0.0);
    scalarField rates(NUM_STATES, 0.0);
    scalarField states(NUM_STATES, 0.0);

    TWorldinitConsts
    (
        constants.data(),
        rates.data(),
        states.data(),
        tissueFlag,
        sex(),
        dict()
    );

    ionicModelIO::applyConstantOverrides
    (
        constants,
        TWorldCONSTANTS_NAMES,
        NUM_CONSTANTS,
        dict(),
        type(),
        tissueFlag
    );

    return constants;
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


Foam::scalar Foam::TWorldBatched::ionicCurrentFromHotPathSupport
(
    const scalarUList& supportValues
) const
{
    return supportValues[Foam::TWORLD_BATCH_SUPPORT_Iion_cm];
}


bool Foam::TWorldBatched::coupledPairSupport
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
    // SR calcium and calsequestrin exchange calcium at more than 100 1/ms
    if (pairI != 0)
    {
        return false;
    }

    stateA = casr;
    stateB = buffers_Csqn;
    slotAA = TWORLD_BATCH_SUPPORT_dfdy_casr;
    slotAB = TWORLD_BATCH_SUPPORT_dfdy_casr_buffers_Csqn;
    slotBA = TWORLD_BATCH_SUPPORT_dfdy_buffers_Csqn_casr;
    slotBB = TWORLD_BATCH_SUPPORT_dfdy_buffers_Csqn;
    return true;
}


bool Foam::TWorldBatched::selfDerivativeFromHotPathSupport
(
    const label stateI,
    const scalarUList& supportValues,
    scalar& selfDerivative
) const
{
    switch (stateI)
    {
        case caj:
            selfDerivative = supportValues[TWORLD_BATCH_SUPPORT_dfdy_caj];
            return true;
        case casl:
            selfDerivative = supportValues[TWORLD_BATCH_SUPPORT_dfdy_casl];
            return true;
        case casr:
            selfDerivative = supportValues[TWORLD_BATCH_SUPPORT_dfdy_casr];
            return true;
        case buffers_Csqn:
            selfDerivative = supportValues[TWORLD_BATCH_SUPPORT_dfdy_buffers_Csqn];
            return true;
        case C0:
            selfDerivative = supportValues[TWORLD_BATCH_SUPPORT_dfdy_C0];
            return true;
        case C1:
            selfDerivative = supportValues[TWORLD_BATCH_SUPPORT_dfdy_C1];
            return true;
        case C2:
            selfDerivative = supportValues[TWORLD_BATCH_SUPPORT_dfdy_C2];
            return true;
        case ::O:
            selfDerivative = supportValues[TWORLD_BATCH_SUPPORT_dfdy_O];
            return true;
        case ::I:
            selfDerivative = supportValues[TWORLD_BATCH_SUPPORT_dfdy_I];
            return true;
        default:
            return false;
    }
}


void Foam::TWorldBatched::evaluateHotPathState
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
            TWorldRushLarsenDispatch[stateI],
            CONSTANTS_,
            algebraics,
            supportValues
        );
    }
    supportValues[Foam::TWORLD_BATCH_SUPPORT_Iion_cm] = algebraics[Iion_cm];
    writeTWorldFastStateDerivatives
    (
        CONSTANTS_.cdata(),
        stateValues,
        algebraics,
        supportValues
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

    for (label stateI = 0; stateI < NUM_STATES; ++stateI)
    {
        projectScalarRushLarsenEntryToSupport
        (
            TWorldRushLarsenDispatch[stateI],
            cellConstants,
            algebraics,
            supportValues
        );
    }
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


bool Foam::TWorldBatched::rushLarsenParametersFromHotPathSupport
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
        TWorldRushLarsenDispatch[stateI],
        CONSTANTS_,
        supportValues,
        VSMALL,
        steadyState,
        tau
    );
}


// Called once per gate and substep by the host kernel loop of this file
__attribute__((always_inline))
bool Foam::TWorldBatched::rushLarsenParametersFromHotPathSupport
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
        TWorldRushLarsenDispatch[stateI],
        CONSTANTS_,
        supportValues,
        VSMALL,
        steadyState,
        tau
    );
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
