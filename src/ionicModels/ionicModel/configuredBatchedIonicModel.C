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

namespace Foam
{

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


void configuredBatchedIonicModel::storeBatchRates(const cellBatch& batch) const
{
    if (batch.pointMap)
        FatalErrorInFunction << type() << " evaluates its own cells only"
            << exit(FatalError);
    const label n = metadata_.nStates;
    scalarField y(n), rates(n);
    scalarField& supportValues = trialSupport_;
    supportValues.setSize(max(nHotPathSupport(), label(1)));
    for (label k=0; k<batch.count; ++k)
    {
        const label i = batch.first+k;
        const cellOdeInputs& input = batch.inputs[k];
        gatherCellState(i, y);
        rates = Zero;
        supportValues = Zero;
        evaluateHotPathStateForCell(i, stageTime(input, batch.time), y, rates, supportValues);
        if (input.prescribedVoltage)
            rates[metadata_.voltageStateI] = nativeVoltageRate(input);
        scatterCellRates(i, rates);
        scatterCellSupport(i, supportValues);
    }
}


void configuredBatchedIonicModel::advanceBatchCells
(
    const cellBatch& batch, scalar dt, bool rushLarsen, const labelList& active
) const
{
    if (batch.pointMap)
        FatalErrorInFunction << type() << " advances its own cells only"
            << exit(FatalError);
    advanceEvaluatedCells
    (
        batch.first, batch.count, dt/metadata_.timeDivisor, rushLarsen,
        solveVmWithinODESolver(), active
    );
}


#ifdef HAS_CUDA

void configuredBatchedIonicModel::beginSharedDevice(const cellDeviceBatch& batch) const
{
    const label N = nCells();
    const bool solveVm = solveVmWithinODESolver();
    // A population member owns its cells: only the tension model maps them
    if (batch.count != N || batch.pointMap)
        FatalErrorInFunction << type() << " advances all its " << N
            << " cells on the device, not " << batch.count << exit(FatalError);
    for (label k=0; k<N; ++k)
    {
        const cellOdeInputs& input = batch.inputs[k];
        if (input.prescribedVoltage == solveVm || (solveVm && !input.useProtocol))
            FatalErrorInFunction << type() << " on the device needs a prescribed"
                << " voltage or its own stimulus protocol in every cell"
                << exit(FatalError);
    }
    sharedKernels_ = sharedDevice();
    if (!sharedKernels_.rates)
        FatalErrorInFunction << type() << " has no device kernels for a shared"
            << " cell system" << exit(FatalError);
    announceCudaExecution();
    prepareCudaStorage(CONSTANTS_);
    uploadHeterogeneousConstants(cuda_);

    const label v = voltageStateIndex();
    if (cuda_.hostDirty)
    {
        cuda_.syncStatesHostToDevice(statesSoAData(), nEqns(), N);
    }
    else if (!solveVm)
    {
        // The voltage of the interval was set on the host
        cuda_.syncStateSliceHostToDevice(statesSoAData() + v*N, v, N);
    }
    if (!solveVm)
    {
        scalarField start(N), rate(N);
        for (label k=0; k<N; ++k)
        {
            start[k] = state(k, v);
            rate[k] = nativeVoltageRate(batch.inputs[k]);
        }
        cuda_.uploadVmExtrapolant(start.cdata(), rate.cdata(), N);
    }
    markIODirty();
}


void configuredBatchedIonicModel::publishSharedDevice(const cellDeviceBatch& batch) const
{
    launchBatchedIonicSignalsKernel
    (
        cuda_.d_states, nCells(), metadata_.voltageStateI, metadata_.spanMv,
        metadata_.offsetMv, metadata_.calciumStateI,
        batch.signal(CouplingSignal::VM), batch.signal(CouplingSignal::CAI)
    );
}


void configuredBatchedIonicModel::ratesSharedDevice
(
    const cellDeviceBatch& batch, const double* bindingRates
) const
{
    sharedKernels_.rates(batch.time/metadata_.timeDivisor, bindingRates);
}


void configuredBatchedIonicModel::advanceSharedDevice
(
    const cellDeviceBatch&, scalar dt, bool rushLarsen, const labelList& active
) const
{
    const label N = nCells();
    const int v = voltageStateIndex();
    const bool solveVm = solveVmWithinODESolver();
    const double dtModel = dt/metadata_.timeDivisor;

    // The active slots: a prefix of the states the step kernel advances,
    // then single slots that take an Euler step
    label prefix = active.empty() ? nEqns() : 0;
    while (prefix < active.size() && active[prefix] == prefix) ++prefix;

    if (rushLarsen)
    {
        sharedKernels_.rushLarsenStep
        (
            cuda_.d_states, cuda_.d_rates, cuda_.d_support, dtModel, int(N),
            int(prefix), solveVm, v
        );
    }
    else
    {
        launchBatchedIonicEulerStepKernel
        (
            cuda_.d_states, cuda_.d_rates, dtModel, N, int(prefix), solveVm, v
        );
    }
    for (label j=prefix; j<active.size(); ++j)
    {
        launchBatchedRowAxpyKernel
        (
            cuda_.d_states + active[j]*N, cuda_.d_rates + active[j]*N,
            dtModel, N
        );
    }
    if (!solveVm)
    {
        launchBatchedRowAxpyKernel
        (
            cuda_.d_states + v*N, cuda_.d_vmStateRate, dtModel, N
        );
    }
}


void configuredBatchedIonicModel::endSharedDevice(const cellDeviceBatch& batch) const
{
    cuda_.deviceDirty = true;
    markIODirty();
    setIOEvaluationModelTime(batch.to/metadata_.timeDivisor);
}


void configuredBatchedIonicModel::deviceReactionCurrent
(
    scalar t, unsigned exchanges, const double* signals, label count,
    scalarField& Im
)
{
    const label N = nCells();
    if (count != N || Im.size() != N || !cuda_.allocated)
        FatalErrorInFunction << "Invalid device reaction of " << type()
            << exit(FatalError);
    const bool feedback = cellOde()->requiredSignals(exchanges);
    sharedKernels_.rates
    (
        t/metadata_.timeDivisor,
        feedback
      ? signals + label(CouplingSignal::TROPONIN_BINDING_RATE)*count
      : nullptr
    );
    sharedKernels_.current
    (
        cuda_.d_support, cuda_.d_Im, sharedKernels_.currentScale, int(N),
        sharedKernels_.currentSlot
    );
    cuda_.downloadIm(Im.data(), N);
    cuda_.deviceDirty = true;
    markIODirty();
    setIOEvaluationModelTime(t/metadata_.timeDivisor);
}

#else

void configuredBatchedIonicModel::beginSharedDevice(const cellDeviceBatch&) const
{
    NotImplemented;
}
void configuredBatchedIonicModel::publishSharedDevice(const cellDeviceBatch&) const
{
    NotImplemented;
}
void configuredBatchedIonicModel::ratesSharedDevice
(
    const cellDeviceBatch&, const double*
) const
{
    NotImplemented;
}
void configuredBatchedIonicModel::advanceSharedDevice
(
    const cellDeviceBatch&, scalar, bool, const labelList&
) const
{
    NotImplemented;
}
void configuredBatchedIonicModel::endSharedDevice(const cellDeviceBatch&) const
{
    NotImplemented;
}
void configuredBatchedIonicModel::deviceReactionCurrent
(
    scalar, unsigned, const double*, label, scalarField&
)
{
    NotImplemented;
}

#endif

}
