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

#include "configuredBatchedIonicModel.H"
#include "stimulusIO.H"
#include <memory>
// Direct isolated wmake builds identify OpenCFD releases by OPENFOAM=YYMM
// even when the top-level build has not supplied OPENFOAM_COM.
#if defined(OPENFOAM_COM) || (defined(OPENFOAM) && OPENFOAM >= 1706)
#define CARDIAC_CUDA_PHASE_PROFILING
#include "profilingTrigger.H"
#endif

namespace Foam
{

namespace
{
    // These are host elapsed scopes, not CUDA kernel duration measurements.
    // Blocking copies include outstanding device work and MPI/MPS contention.
    class cudaPhase
    {
#ifdef CARDIAC_CUDA_PHASE_PROFILING
        std::unique_ptr<profilingTrigger> trigger_;
#endif
    public:
        cudaPhase(bool enabled, const char* name)
        {
#ifdef CARDIAC_CUDA_PHASE_PROFILING
            if (enabled) trigger_.reset(new profilingTrigger(name));
#else
            (void)enabled; (void)name;
#endif
        }

        void stop()
        {
#ifdef CARDIAC_CUDA_PHASE_PROFILING
            trigger_.reset();
#endif
        }
    };
}


void configuredBatchedIonicModel::describeStateUpdates()
{
    const ionicModelFamilyInfo& d = metadata_;

    gateOfState_.setSize(d.nStates, rlNone());
    selfDerivativeSlot_.setSize(d.nStates, -1);
    for (label i = 0; i < d.nGates; ++i)
    {
        gateOfState_[d.gates[i].state] = d.gates[i].entry;
    }
    for (label i = 0; i < d.nFastStates; ++i)
    {
        selfDerivativeSlot_[d.fastStates[i].state] = d.fastStates[i].slot;
    }
    for (label i = 0; i < d.nCoupledPairs; ++i)
    {
        selfDerivativeSlot_[d.coupledPairs[i].a] = d.coupledPairs[i].slotAA;
        selfDerivativeSlot_[d.coupledPairs[i].b] = d.coupledPairs[i].slotBB;
    }

#ifdef HAS_CUDA
    if (!d.deviceLauncher) return;

    if (2*d.nCoupledPairs > maxBatchedCoupledTerms)
    {
        FatalErrorInFunction
            << "More than " << maxBatchedCoupledTerms
            << " coupled terms in ionic model " << type()
            << exit(FatalError);
    }
    if (d.nFastStates + 2*d.nCoupledPairs > maxBatchedFastStates)
    {
        FatalErrorInFunction
            << "More than " << maxBatchedFastStates
            << " fast states in ionic model " << type()
            << exit(FatalError);
    }

    // RL2: the fast states and both members of each pair take their rate at
    // the start state from the midpoint; the pairs add their cross terms
    BatchedFastStateMap& m = deviceMidpointStates_;
    m.n = 0;
    for (label i = 0; i < d.nFastStates; ++i)
    {
        m.state[m.n] = d.fastStates[i].state;
        m.slot[m.n] = d.fastStates[i].slot;
        ++m.n;
    }
    m.nCoupled = 0;
    for (label i = 0; i < d.nCoupledPairs; ++i)
    {
        const ionicCoupledPair& p = d.coupledPairs[i];
        m.state[m.n] = p.a;
        m.slot[m.n] = p.slotAA;
        ++m.n;
        m.state[m.n] = p.b;
        m.slot[m.n] = p.slotBB;
        ++m.n;
        m.coupledState[m.nCoupled] = p.a;
        m.coupledOther[m.nCoupled] = p.b;
        m.coupledSlot[m.nCoupled] = p.slotAB;
        ++m.nCoupled;
        m.coupledState[m.nCoupled] = p.b;
        m.coupledOther[m.nCoupled] = p.a;
        m.coupledSlot[m.nCoupled] = p.slotBA;
        ++m.nCoupled;
    }

    deviceFusedEuler_ =
        d.hasDeviceVariant(batchedDeviceVariant::fusedEuler)
     || (
            d.hasDeviceVariant(batchedDeviceVariant::fusedEulerOnRequest)
         && dict().lookupOrDefault<Switch>("batchedEulerFusion", false)
        );
    if (d.hasDeviceVariant(batchedDeviceVariant::fusedRushLarsenOnRequest))
    {
        deviceFusedRushLarsen_ =
            dict().lookupOrDefault<Switch>("batchedRushLarsenFusion", false);
        profileCudaPhases_ =
            dict().lookupOrDefault<Switch>("batchedCudaDetailedProfiling", false);
    }
#endif
}


#ifdef HAS_CUDA
void configuredBatchedIonicModel::prepareIOAccess
(
    const wordList& requestedNames,
    const bool needsAlgebraics
) const
{
    if (useDevice_ && cuda_.deviceDirty)
    {
        cudaPhase readback(profileCudaPhases_, "cardiac::ionic.cuda.stateAndSupportReadback");
        synchronizeCudaStatesAndSupport();
    }
    batchedIonicModel::prepareIOAccess(requestedNames, needsAlgebraics);
}


bool configuredBatchedIonicModel::beginDeviceInterval
(
    const scalar stepStartTime,
    const scalar deltaT,
    const scalarField* Vm
)
{
    cudaPhase hostPrepare(profileCudaPhases_, "cardiac::ionic.cuda.hostPrepare");
    deviceInterval& s = interval_;
    s.N = nCells();
    if (s.N == 0)
    {
        return false;
    }
    announceCudaExecution();
    const ionicModelFamilyInfo& d = metadata_;
    s.nSub = nSubsteps();
    s.dtModel = deltaT*timeScaleFactor();
    s.dtSubstep = s.dtModel/scalar(s.nSub);
    s.tStart = stepStartTime*timeScaleFactor();
    s.solveVm = solveVmWithinODESolver();
    s.vmStateI = voltageStateIndex();
    s.useVmExtrapolant = hasVmRate() && !s.solveVm;
    s.reuseVoltageSupport =
        d.hasDeviceVariant(batchedDeviceVariant::reuseVoltageGateSupport)
     && canReuseVoltageGateSupport(voltageGateSupportReusable());
    s.euler = useEulerIntegrator();
    const label N = s.N;
    const label vmStateI = s.vmStateI;

    if (s.useVmExtrapolant)
    {
        buildVmExtrapolant(deltaT, s.dtModel, *Vm);
    }

    stimulusPOD_ = stimulusIO::toPOD(stimulusProtocol());

    if (!s.solveVm)
    {
        for (label cellI = 0; cellI < N; ++cellI)
        {
            state(cellI, vmStateI) = vmToState((*Vm)[cellI]);
        }
    }

    markIODirty();
    setIOEvaluationModelTime(s.tStart);

    hostPrepare.stop();
    cudaPhase constantsUpload(profileCudaPhases_, "cardiac::ionic.cuda.allocateAndConstants");
    prepareCudaStorage(CONSTANTS_);
    if (s.useVmExtrapolant)
    {
        cuda_.uploadVmExtrapolant
        (
            vmStateStart_.cdata(),
            vmStateRate_.cdata(),
            static_cast<std::size_t>(N)
        );
    }
    uploadHeterogeneousConstants(cuda_);

    constantsUpload.stop();
    cudaPhase stateUpload(profileCudaPhases_, "cardiac::ionic.cuda.stateUpload");
    if (cuda_.hostDirty)
    {
        cuda_.syncStatesHostToDevice
        (
            statesSoAData(),
            static_cast<std::size_t>(d.nStates),
            static_cast<std::size_t>(N)
        );
    }
    else if (!s.solveVm)
    {
        cuda_.syncStateSliceHostToDevice
        (
            statesSoAData() + std::size_t(vmStateI)*std::size_t(N),
            static_cast<std::size_t>(vmStateI),
            static_cast<std::size_t>(N)
        );
    }
    stateUpload.stop();

    batchedDeviceArgs& args = s.args;
    args = batchedDeviceArgs();
    args.t = s.tStart;
    args.dt = s.dtSubstep;
    args.constants = cuda_.d_constants;
    args.cellConstants =
        hasHeterogeneousConstants() ? cuda_.d_cellConstants : nullptr;
    args.N = static_cast<int>(N);
    args.nStates = static_cast<int>(d.nStates);
    args.states = cuda_.d_states;
    args.rates = cuda_.d_rates;
    args.support = cuda_.d_support;
    args.Im = cuda_.d_Im;
    args.solveVm = s.solveVm;
    args.vmStateI = static_cast<int>(vmStateI);
    args.IionSlot = static_cast<int>(d.IionSlot);
    args.IionScale = d.IionScale;
    args.stimulus = stimulusPOD_;
    s.ratesKernel = s.reuseVoltageSupport
        ? batchedDeviceKernel::ratesReusingVoltageSupport
        : batchedDeviceKernel::rates;
    return true;
}


void configuredBatchedIonicModel::deviceVoltage(const scalar t) const
{
    const deviceInterval& s = interval_;
    if (!s.useVmExtrapolant) return;
    cudaPhase predict(profileCudaPhases_, "cardiac::ionic.cuda.voltagePredictSubmit");
    cuda_.applyVmExtrapolant
    (
        static_cast<double>(t),
        static_cast<double>(s.tStart),
        static_cast<std::size_t>(s.vmStateI),
        static_cast<std::size_t>(s.N)
    );
}


void configuredBatchedIonicModel::deviceSubstep(const label sub) const
{
    deviceInterval& s = interval_;
    const ionicModelFamilyInfo& d = metadata_;
    batchedDeviceArgs& args = s.args;
    const scalar tSub = s.tStart + scalar(sub)*s.dtSubstep;
    const auto launch = [&](const batchedDeviceKernel kernel, const scalar t)
    {
        args.t = t;
        d.deviceLauncher(kernel, args);
    };

    if (s.euler && deviceFusedEuler_)
    {
        cudaPhase fused(profileCudaPhases_, "cardiac::ionic.cuda.fusedEulerSubmit");
        args.dt = s.dtSubstep;
        launch(batchedDeviceKernel::eulerStep, tSub);
    }
    else if (!s.euler && deviceFusedRushLarsen_ && !useRushLarsen2())
    {
        cudaPhase fused(profileCudaPhases_, "cardiac::ionic.cuda.fusedRushLarsenSubmit");
        args.dt = s.dtSubstep;
        launch
        (
            s.reuseVoltageSupport && sub > 0
          ? batchedDeviceKernel::rushLarsenStepReusingVoltageSupport
          : batchedDeviceKernel::rushLarsenStep,
            tSub
        );
    }
    else
    {
        cudaPhase rhs(profileCudaPhases_, "cardiac::ionic.cuda.rhsSubmit");
        launch
        (
            sub > 0 ? s.ratesKernel : batchedDeviceKernel::rates,
            tSub
        );
        rhs.stop();
        cudaPhase advance(profileCudaPhases_, "cardiac::ionic.cuda.rushLarsenStepSubmit");
        if (s.euler)
        {
            args.dt = s.dtSubstep;
            launchBatchedEulerStepKernel(args);
        }
        else
        {
            const auto rushLarsenStep = [&](const scalar dtStage)
            {
                args.dt = dtStage;
                d.deviceLauncher(batchedDeviceKernel::rushLarsenUpdate, args);
            };
            if (useRushLarsen2())
            {
                // Half step, rates at the midpoint, full step from the
                // start state
                rushLarsen2SubstepOnDevice
                (
                    tSub, s.dtSubstep, s.tStart, s.useVmExtrapolant,
                    deviceMidpointStates_,
                    [&](const scalar tMid) { launch(s.ratesKernel, tMid); },
                    rushLarsenStep
                );
            }
            else
            {
                rushLarsenStep(s.dtSubstep);
            }
        }
    }
}


void configuredBatchedIonicModel::endDeviceInterval(scalarField& Im) const
{
    deviceInterval& s = interval_;
    const ionicModelFamilyInfo& d = metadata_;
    batchedDeviceArgs& args = s.args;
    const scalar tEnd = s.tStart + s.dtModel;
    deviceVoltage(tEnd);
    cudaPhase finalCurrent(profileCudaPhases_, "cardiac::ionic.cuda.finalCurrentSubmit");
    args.t = tEnd;
    if ((s.euler && deviceFusedEuler_) || deviceFusedRushLarsen_)
    {
        args.dt = 0.0;
        d.deviceLauncher
        (
            s.reuseVoltageSupport
          ? batchedDeviceKernel::currentReusingVoltageSupport
          : batchedDeviceKernel::current,
            args
        );
    }
    else
    {
        d.deviceLauncher(s.ratesKernel, args);
        launchBatchedScaleIonKernel(args);
    }
    finalCurrent.stop();
    cudaPhase download(profileCudaPhases_, "cardiac::ionic.cuda.waitAndCurrentDownload");
    cuda_.downloadIm(Im.data(), static_cast<std::size_t>(s.N));
    cuda_.deviceDirty = true;
    setIOEvaluationModelTime(tEnd);
}


void configuredBatchedIonicModel::solveOnDevice
(
    const scalar stepStartTime,
    const scalar deltaT,
    const scalarField& Vm,
    scalarField& Im
)
{
    if (beginDeviceInterval(stepStartTime, deltaT, &Vm))
    {
        // Submission timing excludes asynchronous kernel execution; use a
        // CUDA trace for kernel durations. The final blocking download waits
        // for completion.
        cudaPhase submit(profileCudaPhases_, "cardiac::ionic.cuda.submit");
        const deviceInterval& s = interval_;
        for (label sub = 0; sub < s.nSub; ++sub)
        {
            deviceVoltage(s.tStart + scalar(sub)*s.dtSubstep);
            deviceSubstep(sub);
        }
        submit.stop();
        endDeviceInterval(Im);
    }
    clearVmRate();
}


bool configuredBatchedIonicModel::onDevice() const
{
    return useDevice_;
}


void configuredBatchedIonicModel::beginReaction
(
    scalar start, scalar dt, const scalarField* Vm
)
{
    if (!useDevice_)
    {
        batchedIonicModel::beginReaction(start, dt, Vm);
        return;
    }
    deviceActive_ = beginDeviceInterval(start, dt, Vm);
}


void configuredBatchedIonicModel::reactionPublishDevice
(
    const cellDeviceBatch& batch
) const
{
    if (!deviceActive_) return;
    deviceInterval& s = interval_;
    if (!batch.observe)
    {
        deviceVoltage(s.tStart + scalar(batch.substep)*s.dtSubstep);
    }
    s.args.pulse = batchedPulseWindows();
    if (batch.stimulusOn)
    {
        const StimulusProtocol& protocol = stimulusProtocol();
        s.args.pulse.on = batch.stimulusOn;
        s.args.pulse.off = batch.stimulusOff;
        s.args.pulse.timeScaleFactor = timeScaleFactor();
        s.args.pulse.inside = stimulusIO::localPulseTime(protocol, true);
        s.args.pulse.after = stimulusIO::localPulseTime(protocol, false);
    }
    const ionicModelFamilyInfo& u = familyInfo();
    launchBatchedPublishKernel
    (
        cuda_.d_states, static_cast<int>(s.N),
        static_cast<int>(u.voltageStateI), u.spanMv, u.offsetMv,
        static_cast<int>(u.calciumStateI),
        batch.row(CouplingSignal::VM), batch.row(CouplingSignal::CAI)
    );
}


void configuredBatchedIonicModel::reactionAdvanceDevice
(
    const cellDeviceBatch& batch
) const
{
    if (deviceActive_) deviceSubstep(batch.substep);
}


void configuredBatchedIonicModel::endReactions(scalarField& current)
{
    if (!useDevice_)
    {
        ionicModel::endReactions(current);
        return;
    }
    current.setSize(nCells());
    if (deviceActive_) endDeviceInterval(current);
    deviceActive_ = false;
}


void configuredBatchedIonicModel::finishReaction()
{
    if (!useDevice_) batchedIonicModel::finishReaction();
}
#else

bool configuredBatchedIonicModel::onDevice() const
{
    return false;
}


void configuredBatchedIonicModel::beginReaction
(
    scalar start, scalar dt, const scalarField* Vm
)
{
    batchedIonicModel::beginReaction(start, dt, Vm);
}


void configuredBatchedIonicModel::reactionPublishDevice(const cellDeviceBatch&) const
{}


void configuredBatchedIonicModel::reactionAdvanceDevice(const cellDeviceBatch&) const
{}


void configuredBatchedIonicModel::endReactions(scalarField& current)
{
    ionicModel::endReactions(current);
}


void configuredBatchedIonicModel::finishReaction()
{
    batchedIonicModel::finishReaction();
}
#endif


bool configuredBatchedIonicModel::supportsReactionDevice
(
    cellOdeMethods::method m, unsigned exchanges
) const
{
    return onDevice() && metadata_.deviceLauncher
        && m != cellOdeMethods::adaptive
        && !cellOde()->requiredSignals(exchanges);
}


void configuredBatchedIonicModel::trialRates
(
    label i, scalar t, const scalar* y, scalar* rates
) const
{
    const scalarUList stateValues(const_cast<scalar*>(y), metadata_.nStates);
    scalarUList rateValues(rates, metadata_.nStates);
    rateValues = 0.0;
    scalarField& support = trialSupport_;
    support.setSize(max(activeHotPathSupportSize(true), label(1)));
    support = Zero;
    evaluateHotPathStateForCell(i, t, stateValues, rateValues, support);
}

scalar configuredBatchedIonicModel::reactionCurrent
(
    label i, scalar t, const cellSignals&, unsigned
)
{
    const scalar nativeTime = t/metadata_.timeDivisor;
    scalarField& y = reactionStates_;
    scalarField& rates = reactionRates_;
    scalarField& a = reactionAlgebraics_;
    y.setSize(metadata_.nStates);
    rates.setSize(metadata_.nStates);
    a.setSize(metadata_.nAlgebraics);
    rates = Zero;
    a = Zero;
    gatherCellState(i, y);
    evaluateState(i, nativeTime, y, rates, a);
    scatterCellRatesAndAlgebraics(i, rates, a);
    setIOEvaluationModelTime(nativeTime);
    markIODirty();
    return ionicCurrentFromEvaluation(a);
}

}
