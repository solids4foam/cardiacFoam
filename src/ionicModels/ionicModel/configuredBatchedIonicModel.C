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


void configuredBatchedIonicModel::solveOnDevice
(
    const scalar stepStartTime,
    const scalar deltaT,
    const scalarField& Vm,
    scalarField& Im
)
{
    cudaPhase hostPrepare(profileCudaPhases_, "cardiac::ionic.cuda.hostPrepare");
    const label N = nCells();
    if (N == 0)
    {
        clearVmRate();
        return;
    }
    announceCudaExecution();
    const ionicModelFamilyInfo& d = metadata_;
    const label nSub = nSubsteps();
    const scalar dtModel = deltaT*timeScaleFactor();
    const scalar dtSubstep = dtModel/scalar(nSub);
    const scalar tStart = stepStartTime*timeScaleFactor();
    const bool solveVm = solveVmWithinODESolver();
    const label vmStateI = voltageStateIndex();
    const bool useVmExtrapolant = hasVmRate() && !solveVm;
    const bool reuseVoltageSupport =
        d.hasDeviceVariant(batchedDeviceVariant::reuseVoltageGateSupport)
     && canReuseVoltageGateSupport(voltageGateSupportReusable());
    const bool euler = useEulerIntegrator();

    if (useVmExtrapolant)
    {
        buildVmExtrapolant(deltaT, dtModel, Vm);
    }

    stimulusPOD_ = stimulusIO::toPOD(stimulusProtocol());

    if (!solveVm)
    {
        for (label cellI = 0; cellI < N; ++cellI)
        {
            state(cellI, vmStateI) = vmToState(Vm[cellI]);
        }
    }

    markIODirty();
    setIOEvaluationModelTime(tStart);

    hostPrepare.stop();
    cudaPhase constantsUpload(profileCudaPhases_, "cardiac::ionic.cuda.allocateAndConstants");
    prepareCudaStorage(CONSTANTS_);
    if (useVmExtrapolant)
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
    else if (!solveVm)
    {
        cuda_.syncStateSliceHostToDevice
        (
            statesSoAData() + std::size_t(vmStateI)*std::size_t(N),
            static_cast<std::size_t>(vmStateI),
            static_cast<std::size_t>(N)
        );
    }
    stateUpload.stop();

    batchedDeviceArgs args;
    args.t = tStart;
    args.dt = dtSubstep;
    args.constants = cuda_.d_constants;
    args.cellConstants =
        hasHeterogeneousConstants() ? cuda_.d_cellConstants : nullptr;
    args.N = static_cast<int>(N);
    args.nStates = static_cast<int>(d.nStates);
    args.states = cuda_.d_states;
    args.rates = cuda_.d_rates;
    args.support = cuda_.d_support;
    args.Im = cuda_.d_Im;
    args.solveVm = solveVm;
    args.vmStateI = static_cast<int>(vmStateI);
    args.IionSlot = static_cast<int>(d.IionSlot);
    args.IionScale = d.IionScale;
    args.stimulus = stimulusPOD_;

    const auto launch = [&](const batchedDeviceKernel kernel, const scalar t)
    {
        args.t = t;
        d.deviceLauncher(kernel, args);
    };
    const batchedDeviceKernel ratesKernel = reuseVoltageSupport
        ? batchedDeviceKernel::ratesReusingVoltageSupport
        : batchedDeviceKernel::rates;
    const auto applyVmExtrapolant = [&](const scalar t)
    {
        cuda_.applyVmExtrapolant
        (
            static_cast<double>(t),
            static_cast<double>(tStart),
            static_cast<std::size_t>(vmStateI),
            static_cast<std::size_t>(N)
        );
    };

    // Submission timing excludes asynchronous kernel execution; use a CUDA
    // trace for kernel durations. The final blocking download waits for
    // completion.
    cudaPhase submit(profileCudaPhases_, "cardiac::ionic.cuda.submit");
    for (label sub = 0; sub < nSub; ++sub)
    {
        const scalar tSub = tStart + scalar(sub)*dtSubstep;
        if (useVmExtrapolant)
        {
            cudaPhase predict(profileCudaPhases_, "cardiac::ionic.cuda.voltagePredictSubmit");
            applyVmExtrapolant(tSub);
        }
        if (euler && deviceFusedEuler_)
        {
            cudaPhase fused(profileCudaPhases_, "cardiac::ionic.cuda.fusedEulerSubmit");
            args.dt = dtSubstep;
            launch(batchedDeviceKernel::eulerStep, tSub);
        }
        else if (!euler && deviceFusedRushLarsen_ && !useRushLarsen2())
        {
            cudaPhase fused(profileCudaPhases_, "cardiac::ionic.cuda.fusedRushLarsenSubmit");
            args.dt = dtSubstep;
            launch
            (
                reuseVoltageSupport && sub > 0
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
                sub > 0 ? ratesKernel : batchedDeviceKernel::rates,
                tSub
            );
            rhs.stop();
            cudaPhase advance(profileCudaPhases_, "cardiac::ionic.cuda.rushLarsenStepSubmit");
            if (euler)
            {
                args.dt = dtSubstep;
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
                        tSub, dtSubstep, tStart, useVmExtrapolant,
                        deviceMidpointStates_,
                        [&](const scalar tMid) { launch(ratesKernel, tMid); },
                        rushLarsenStep
                    );
                }
                else
                {
                    rushLarsenStep(dtSubstep);
                }
            }
        }
    }

    if (useVmExtrapolant)
    {
        applyVmExtrapolant(tStart + dtModel);
    }
    cudaPhase finalCurrent(profileCudaPhases_, "cardiac::ionic.cuda.finalCurrentSubmit");
    if ((euler && deviceFusedEuler_) || deviceFusedRushLarsen_)
    {
        args.dt = 0.0;
        launch
        (
            reuseVoltageSupport
          ? batchedDeviceKernel::currentReusingVoltageSupport
          : batchedDeviceKernel::current,
            tStart + dtModel
        );
    }
    else
    {
        launch(ratesKernel, tStart + dtModel);
        launchBatchedScaleIonKernel(args);
    }
    finalCurrent.stop();
    submit.stop();
    cudaPhase download(profileCudaPhases_, "cardiac::ionic.cuda.waitAndCurrentDownload");
    cuda_.downloadIm(Im.data(), static_cast<std::size_t>(N));
    cuda_.deviceDirty = true;
    setIOEvaluationModelTime(tStart + dtModel);
    clearVmRate();
}
#endif

void configuredBatchedIonicModel::trialRates
(
    label i, scalar t, const scalar* y, scalar* rates, cellGate* gates
) const
{
    const scalarUList stateValues(const_cast<scalar*>(y), metadata_.nStates);
    scalarUList rateValues(rates, metadata_.nStates);
    rateValues = 0.0;
    scalarField& support = trialSupport_;
    support.setSize(max(activeHotPathSupportSize(!gates), label(1)));
    support = Zero;
    evaluateHotPathStateForCell(i, t, stateValues, rateValues, support);
    if (gates)
    {
        forAll(stateValues, j)
        {
            auto& g = gates[j];
            if (!rushLarsenParametersFromHotPathSupportForCell
                (i, j, stateValues, rateValues, support, g.steady, g.tau))
            {
                g = {};
            }
        }
    }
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
