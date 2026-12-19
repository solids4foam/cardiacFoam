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

#include "AlievPanfilovBatched.H"
#include "AlievPanfilov_1996Batch.H"
#include <cmath>

namespace Foam
{
    const ionicModelFamilyInfo& AlievPanfilovFamilyInfo();
}

#include "addToRunTimeSelectionTable.H"
#include "Pstream.H"
#include "stimulusIO.H"

#ifdef HAS_CUDA
#include <cuda_runtime.h>

namespace Foam
{
    void launchAlievPanfilovBatchKernel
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

    void launchAlievPanfilovEulerStepKernel
    (
        double* d_STATES,
        const double* d_RATES,
        double dt,
        int N,
        int nStates,
        bool solveVm,
        int vmStateI
    );

    void launchAlievPanfilovRushLarsenStepKernel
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

    void launchAlievPanfilovScaleIonKernel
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
    defineTypeNameAndDebug(AlievPanfilovBatched, 0);
    defineTypeNameAndDebug(AlievPanfilovcompactBatched, 0);
    addToRunTimeSelectionTable
    (
        ionicModel,
        AlievPanfilovcompactBatched,
        dictionary
    );
}

Foam::AlievPanfilovBatched::AlievPanfilovBatched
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
        AlievPanfilovFamilyInfo()
    ),
    stimulusPOD_()
{
    ionicModel::setTissueFromDict();

    double initialRates[NUM_STATES] = {0.0};
    double initialStates[NUM_STATES] = {0.0};

    AlievPanfilovinitConsts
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

    setHotPathSupportSize(NUM_ALIEVPANFILOV_BATCH_SUPPORT);
}

Foam::AlievPanfilovcompactBatched::AlievPanfilovcompactBatched
(
    const dictionary& dict,
    const label num,
    const scalar initialDeltaT,
    const Switch solveVmWithinODESolver
)
:
    AlievPanfilovBatched(dict, num, initialDeltaT, solveVmWithinODESolver)
{}

Foam::AlievPanfilovBatched::~AlievPanfilovBatched() = default;


Foam::List<Foam::word>
Foam::AlievPanfilovBatched::supportedTissueTypes() const
{
    return {"myocyte"};
}


Foam::scalarField Foam::AlievPanfilovBatched::constantsForTissue
(
    const label tissueFlag
) const
{
    scalarField constants(NUM_CONSTANTS, 0.0);
    scalarField rates(NUM_STATES, 0.0);
    scalarField states(NUM_STATES, 0.0);

    AlievPanfilovinitConsts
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


Foam::scalarField Foam::AlievPanfilovBatched::initialStatesForTissue
(
    const label tissueFlag
) const
{
    scalarField constants(NUM_CONSTANTS, 0.0);
    scalarField rates(NUM_STATES, 0.0);
    scalarField states(NUM_STATES, 0.0);

    AlievPanfilovinitConsts
    (
        constants.data(), rates.data(), states.data(), tissueFlag, dict()
    );

    return states;
}

void Foam::AlievPanfilovBatched::evaluateState
(
    const scalar modelTime,
    const scalarUList& stateValues,
    scalarUList& rateValues,
    scalarUList& algebraicValues
) const
{
    AlievPanfilovcomputeVariables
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


void Foam::AlievPanfilovBatched::evaluateState
(
    const label cellI,
    const scalar modelTime,
    const scalarUList& stateValues,
    scalarUList& rateValues,
    scalarUList& algebraicValues
) const
{
    scalarField& cellConstants = constants(cellI);
    AlievPanfilovcomputeVariables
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

Foam::scalar Foam::AlievPanfilovBatched::ionicCurrentFromHotPathSupport
(
    const scalarUList& supportValues
) const
{
    return 100.0*supportValues[ALIEVPANFILOV_BATCH_SUPPORT_Iion_cm];
}

void Foam::AlievPanfilovBatched::evaluateHotPathState
(
    const scalar modelTime,
    const scalarUList& stateValues,
    scalarUList& rateValues,
    scalarUList& supportValues
) const
{
    scalarField algebraics(NUM_ALGEBRAIC, 0.0);
    evaluateState(modelTime, stateValues, rateValues, algebraics);

    supportValues[ALIEVPANFILOV_BATCH_SUPPORT_tau_recovery_r] =
        1.0/algebraics[AV_eps];
    supportValues[ALIEVPANFILOV_BATCH_SUPPORT_gInf_recovery_r] =
        -CONSTANTS_[AC_k]*stateValues[u]
       *(stateValues[u] - (CONSTANTS_[AC_a] + 1.0));
    supportValues[ALIEVPANFILOV_BATCH_SUPPORT_Iion_cm] =
        algebraics[Iion_cm];
}


void Foam::AlievPanfilovBatched::evaluateHotPathState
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

    supportValues[ALIEVPANFILOV_BATCH_SUPPORT_tau_recovery_r] =
        1.0/algebraics[AV_eps];
    supportValues[ALIEVPANFILOV_BATCH_SUPPORT_gInf_recovery_r] =
        -cellConstants[AC_k]*stateValues[u]
       *(stateValues[u] - (cellConstants[AC_a] + 1.0));
    supportValues[ALIEVPANFILOV_BATCH_SUPPORT_Iion_cm] =
        algebraics[Iion_cm];
}


void Foam::AlievPanfilovBatched::solveODE
(
    const scalar stepStartTime,
    const scalar deltaT,
    const scalarField& Vm,
    scalarField& Im
)
{
    solveODEImpl(*this, stepStartTime, deltaT, Vm, Im);
}

void Foam::AlievPanfilovcompactBatched::solveODE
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
Foam::AlievPanfilovcompactBatched::sharedDevice() const
{
    sharedDeviceKernels kernels;
    const StimulusProtocolPOD stimulus = stimulusIO::toPOD(stimulusProtocol());
    kernels.rates = [this, stimulus](double t, const double*)
    {
        launchAlievPanfilovBatchKernel
        (
            t, cuda_.d_constants, cuda_.d_cellConstants,
            hasHeterogeneousConstants(), int(nCells()),
            cuda_.d_states, cuda_.d_rates, cuda_.d_support,
            solveVmWithinODESolver(), stimulus
        );
    };
    kernels.rushLarsenStep = launchAlievPanfilovRushLarsenStepKernel;
    kernels.current = launchAlievPanfilovScaleIonKernel;
    kernels.currentScale = 100.0;
    kernels.currentSlot = ALIEVPANFILOV_BATCH_SUPPORT_Iion_cm;
    return kernels;
}


void Foam::AlievPanfilovcompactBatched::solveOnDevice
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
            state(cellI, u) = vmToState(Vm[cellI]);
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
        launchAlievPanfilovBatchKernel
        (
            tSub, cuda_.d_constants, cuda_.d_cellConstants, hasHeterogeneousConstants(), static_cast<int>(N),
            cuda_.d_states, cuda_.d_rates, cuda_.d_support,
            solveVm, stimulusPOD_
        );
        if (useEulerIntegrator())
        {
            launchAlievPanfilovEulerStepKernel
            (
                cuda_.d_states, cuda_.d_rates,
                static_cast<double>(dtSubstep),
                static_cast<int>(N),
                static_cast<int>(NUM_STATES),
                solveVm,
                static_cast<int>(u)
            );
        }
        else
        {
            const auto rushLarsenStep = [&](const scalar dtStage)
            {
                launchAlievPanfilovRushLarsenStepKernel
                (
                    cuda_.d_states, cuda_.d_rates, cuda_.d_support,
                    static_cast<double>(dtStage), static_cast<int>(N), static_cast<int>(NUM_STATES), solveVm, static_cast<int>(u)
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
                        launchAlievPanfilovBatchKernel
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
    launchAlievPanfilovBatchKernel
    (
        tStart + dtModel, cuda_.d_constants, cuda_.d_cellConstants, hasHeterogeneousConstants(), static_cast<int>(N),
        cuda_.d_states, cuda_.d_rates, cuda_.d_support,
        solveVm, stimulusPOD_
    );
    launchAlievPanfilovScaleIonKernel
    (
        cuda_.d_support, cuda_.d_Im, 100.0,
        static_cast<int>(N),
        static_cast<int>(ALIEVPANFILOV_BATCH_SUPPORT_Iion_cm)
    );
    cuda_.downloadIm(Im.data(), static_cast<std::size_t>(N));
    cuda_.deviceDirty = true;
    setIOEvaluationModelTime(tStart + dtModel);
    clearVmRate();
}
#endif // HAS_CUDA


bool Foam::AlievPanfilovBatched::rushLarsenParametersFromHotPathSupport
(
    const label stateI,
    const scalarUList& stateValues,
    const scalarUList& rateValues,
    const scalarUList& supportValues,
    scalar& steadyState,
    scalar& tau
) const
{
    if (stateI != recovery_r) return false;

    tau = supportValues[ALIEVPANFILOV_BATCH_SUPPORT_tau_recovery_r];
    steadyState = supportValues[ALIEVPANFILOV_BATCH_SUPPORT_gInf_recovery_r];
    return validRushLarsenParameters(tau, steadyState);
}


bool Foam::AlievPanfilovBatched::rushLarsenParametersFromHotPathSupport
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
    (void)cellI;
    if (stateI != recovery_r) return false;

    tau = supportValues[ALIEVPANFILOV_BATCH_SUPPORT_tau_recovery_r];
    steadyState = supportValues[ALIEVPANFILOV_BATCH_SUPPORT_gInf_recovery_r];
    return validRushLarsenParameters(tau, steadyState);
}

void Foam::AlievPanfilovBatched::derivatives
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
