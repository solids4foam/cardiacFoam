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

#include "ionicModel.H"
#include "ionicHeterogeneityOrchestrator.H"
#include "ionicSelector.H"
#include "ionicVariableCompatibility.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
defineTypeNameAndDebug(ionicModel, 0);
defineRunTimeSelectionTable(ionicModel, dictionary);
} // namespace Foam

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::ionicModel::ionicModel(const dictionary& dict,
                             const label num, const scalar initialDeltaT,
                             const Switch solveVmWithinODESolver)
    : ODESystem(), odeSolver_(), dict_(dict),
      step_(num, initialDeltaT), tissue_(-1), sex_(0),
      solveVmWithinODESolver_(solveVmWithinODESolver),
      VmRatePtr_(nullptr), activeVmRate_(0.0)
{
    if (dict_.found("outputVariables"))
    {
        const dictionary& outDict = dict_.subDict("outputVariables");

        if (outDict.found("export"))
        {
            outDict.lookup("export") >> variableExport_;
        }

        if (outDict.found("debug"))
        {
            outDict.lookup("debug") >> debugVarNames_;
        }
    }
}

void ::Foam::ionicModel::setTissueFromDict()
{
    tissue_ = ionicSelector::selectTissue(dict_, supportedTissueTypes());
}

void ::Foam::ionicModel::setSexFromDict()
{
    const List<word> supported = supportedSexTypes();
    if (supported.empty())
    {
        sex_ = 0;
        return;
    }
    sex_ = ionicSelector::selectSex(dict_, supported);
}

void ::Foam::ionicModel::applyIonicConstantOverrides() const
{
    if (!dict_.found("ionicConstantOverrides"))
    {
        return;
    }

    scalarField* constantsPtr = ioMutableConstantsPtr();
    if (!constantsPtr)
    {
        FatalErrorInFunction
            << "ionicConstantOverrides was requested for ionic model "
            << type()
            << ", but this model does not expose mutable constants."
            << exit(FatalError);
    }

    ionicModelIO::applyConstantOverrides
    (
        *constantsPtr,
        ioConstantNames(),
        ioNumConstants(),
        dict_,
        type(),
        tissue_
    );
}

// * * * * * * * * * * * * * * * * Selectors * * * * * * * * * * * * * * * * //

Foam::autoPtr<Foam::ionicModel> Foam::ionicModel::New(
    const dictionary& dict, const label nIntegrationPoints,
    const scalar initialDeltaT, const Switch solveVmWithinODESolver)
{
    const word modelType(dict.lookup("ionicModel"));
    auto *ctorPtr = dictionaryConstructorTable(modelType);

    if (!ctorPtr)
    {
        FatalIOErrorInLookup(dict, "ionicModel", modelType,
                             *dictionaryConstructorTablePtr_)
            << exit(FatalIOError);
    }

    return autoPtr<ionicModel>
    (
        ctorPtr(dict, nIntegrationPoints, initialDeltaT, solveVmWithinODESolver)
    );
}

// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::ionicModel::~ionicModel()
{}

// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //


bool Foam::ionicModel::utilitiesMode() const
{
    return dict_.found("utilities")
        && readBool(dict_.lookup("utilities"));
}

Foam::label
Foam::ionicModel::sampleIntegrationPoint(const label nPoints) const
{
    if (nPoints <= 0)
    {
        return 0;
    }

    const label requested =
        dict_.lookupOrDefault<label>("initSampleCell", 0);

    return max(label(0), min(requested, nPoints - 1));
}

void Foam::ionicModel::advanceReaction
(
    scalar start, scalar dt, const scalarField& Vm, scalarField& Im
)
{
    const label count = step_.size();
    if
    (
        !(dt > 0) || Im.size() != count
     || (!solveVmWithinODESolver() && Vm.size() != count)
     || (VmRatePtr_ && VmRatePtr_->size() != count)
    )
    {
        FatalErrorInFunction << "Invalid ionic fields or step for " << type()
            << exit(FatalError);
    }
    if (count) solveODE(start, dt, Vm, Im);
    clearVmRate();
}


bool Foam::ionicModel::hasSignal(const CouplingSignal s) const
{
    const label vmIdx = ionicVariableCompatibility::findVmStateIndex(
        ioStateNames(), ioNumStates());
    const label caiIdx = calciumStateIndex();

    switch (s)
    {
        case CouplingSignal::VM:
        {
            if (ioVmTransform())
            {
                return true;
            }

            return vmIdx >= 0;
        }
        case CouplingSignal::CAI:
        {
            return caiIdx >= 0;
        }
        default:
            return false;
    }
}

Foam::scalar Foam::ionicModel::signal(const label i,
                                      const CouplingSignal s) const
{
    const auto *statesPtr = ioStatesPtr();
    if (!statesPtr || statesPtr->empty())
    {
        FatalErrorInFunction
            << "Requested coupling signal " << static_cast<int>(s)
            << " from ionicModel, but state storage is not available."
            << abort(FatalError);
    }

    if (i < 0 || i >= statesPtr->size())
    {
        FatalErrorInFunction
            << "Requested coupling signal index i=" << i
            << " but valid integration-point range is [0, "
            << (statesPtr->size() - 1) << "]."
            << abort(FatalError);
    }

    const scalarField& state = (*statesPtr)[i];

    if (s == CouplingSignal::VM)
    {
        const ionicModelIO::VmTransform transformVm = ioVmTransform();
        if (transformVm)
        {
            return transformVm(state);
        }

        const label vmIdx = ionicVariableCompatibility::findVmStateIndex(
            ioStateNames(), ioNumStates());
        if (vmIdx >= 0 && vmIdx < state.size())
        {
            return state[vmIdx];
        }
    }
    else if (s == CouplingSignal::CAI)
    {
        const label caiIdx = calciumStateIndex();
        if (caiIdx >= 0 && caiIdx < state.size())
        {
            return state[caiIdx];
        }
    }

    FatalErrorInFunction
        << "Requested coupling signal " << static_cast<int>(s)
        << " from ionicModel, but this ionic model does not provide it."
        << abort(FatalError);

    return 0.0;
}

void Foam::ionicModel::exportFields(const wordList& fieldNames,
                                    PtrList<volScalarField>& outFields) const
{
    if (!hasIOMetadata())
    {
        FatalErrorInFunction
            << "I/O metadata not available for ionic model " << typeName
            << ". Override exportFields() or provide io* hooks."
            << exit(FatalError);
    }

    const auto *statesPtr = ioStatesPtr();
    const auto *algebraicPtr = ioAlgebraicPtr();
    const auto *ratesPtr = ioRatesPtr();

    if (!statesPtr || !algebraicPtr || !ratesPtr)
    {
        FatalErrorInFunction
            << "I/O storage pointers are not available for ionic model "
            << typeName
            << ". Override exportFields() or provide io* hooks "
            << "(including ioRatesPtr)." << exit(FatalError);
    }

    ionicModelIO::exportStateFields
    (
        *statesPtr,
        *algebraicPtr,
        *ratesPtr,
        fieldNames,
        ioStateNames(),
        ioNumStates(),
        ioAlgebraicNames(),
        ioNumAlgebraic(),
        exportTransferSelectedPlanCache_,
        outFields
    );
}

void Foam::ionicModel::importFields(const volScalarField& Vm,
                                    const wordList& fieldNames,
                                    const PtrList<volScalarField>& inFields)
{
    PtrList<scalarField> *statesPtr =
        const_cast<PtrList<scalarField> *>(ioStatesPtr());

    if (!statesPtr || statesPtr->empty())
    {
        return;
    }

    const label nStates = ioNumStates();
    if (nStates <= 0 || !ioStateNames())
    {
        return;
    }

    ionicModelIO::importStateFields
    (
        *statesPtr,
        Vm,
        inFields,
        fieldNames,
        ioStateNames(),
        nStates,
        ioAlgebraicNames(),
        ioNumAlgebraic(),
        importTransferSelectedPlanCache_
    );
}


// * * * * * * * * * * * Heterogeneity Functions * * * * * * * * * * * * * * //

void Foam::ionicModel::configureIonicHeterogeneity
(
    const scalarField& transmuralDistance,
    const dictionary& heterogeneityDict
)
{
    (void)transmuralDistance;
    (void)heterogeneityDict;

    FatalErrorInFunction
        << "ionicHeterogeneity was requested for ionic model " << type()
        << ", but this model does not support spatial ionic heterogeneity."
        << exit(FatalError);
}


void Foam::ionicModel::configureGradientAxisHeterogeneity
(
    const scalarField& fieldValues,
    const dictionary& dict
)
{
    (void)fieldValues;
    (void)dict;

    FatalErrorInFunction
        << "gradientAxes heterogeneity was requested for ionic model " << type()
        << ", but this model does not support gradient-axis heterogeneity."
        << exit(FatalError);
}


Foam::scalarField Foam::ionicModel::constantsForTissue
(
    const label tissueFlag
) const
{
    return scalarField();
}


Foam::scalarField Foam::ionicModel::initialStatesForTissue
(
    const label tissueFlag
) const
{
    return scalarField();
}

void Foam::ionicModel::configureGradientAxisHeterogeneityImpl
(
    const scalarField& fieldValues,
    const dictionary& dict,
    PtrList<scalarField>& heterogeneousConstants
) const
{
    ionicHeterogeneityOrchestrator::configureGradientAxisHeterogeneity
    (
        *this, fieldValues, dict, heterogeneousConstants
    );
}


void Foam::ionicModel::configureRegionHeterogeneity
(
    const scalarField& transmuralDistance,
    const dictionary& heterogeneityDict,
    PtrList<scalarField>& heterogeneousConstants,
    PtrList<scalarField>* heterogeneousInitialStates
) const
{
    ionicHeterogeneityOrchestrator::configureRegionHeterogeneity
    (
        *this, transmuralDistance, heterogeneityDict, heterogeneousConstants,
        heterogeneousInitialStates
    );
}


Foam::scalar Foam::ionicModel::activationPulseDuration() const
{
    const StimulusProtocol& pulse = stimulus_;

    // The first pulse is on halfway through it and off half a pulse later
    if
    (
        !(pulse.stimDuration > 0)
     || stimulusIO::computeStimulus
        (
            stimulusIO::localPulseTime(pulse, true), pulse
        ) == 0
     || stimulusIO::computeStimulus
        (
            stimulusIO::localPulseTime(pulse, false), pulse
        ) != 0
    )
    {
        FatalIOErrorInFunction(dict_)
            << type() << ": a cell excited at its activation time fires the "
            << "first pulse of singleCellStimulus. Give stim_amplitude, "
            << "stim_duration (ms), nstim1 of at least 1 and stim_period_S1 "
            << "longer than 1.5 stim_duration; stim_start and the other "
            << "pulses are not used."
            << exit(FatalIOError);
    }

    return pulse.stimDuration*protocolTimeUnit();
}


bool Foam::ionicModel::VmFromState(scalarField& Vm) const
{
    const PtrList<scalarField>* statesPtr = ioStatesPtr();

    if (!statesPtr)
    {
        return false;
    }

    if (statesPtr->size() != Vm.size())
    {
        FatalErrorInFunction
            << type() << " holds " << statesPtr->size() << " states, but Vm"
            << " has " << Vm.size() << " values."
            << exit(FatalError);
    }

    const ionicModelIO::VmTransform transform = ioVmTransform();

    // Model voltage in mV, Vm in V
    forAll(Vm, i)
    {
        const scalarField& state = (*statesPtr)[i];
        Vm[i] = 1e-3*(transform ? transform(state) : state[0]);
    }

    return true;
}


bool Foam::ionicModel::setStates(const UList<scalarField>& states)
{
    PtrList<scalarField>* statesPtr =
        const_cast<PtrList<scalarField>*>(ioStatesPtr());

    if (!statesPtr || statesPtr->size() != states.size())
    {
        return false;
    }

    forAll(states, i)
    {
        (*statesPtr)[i] = states[i];
    }

    return true;
}


Foam::label Foam::ionicModel::prePaceToConvergence
(
    const scalar dt,
    const scalar tolerance,
    const scalar absoluteTolerance,
    const label minBeats,
    const label maxBeats,
    const scalar beatComparisonInterval,
    prePacingCoupling* coupling
)
{
    const PtrList<scalarField>* statesPtr = ioStatesPtr();

    if (!statesPtr || statesPtr->size() != 1)
    {
        FatalErrorInFunction
            << "prePaceToConvergence requires a single-integration-point "
            << "ionic model instance (nIntegrationPoints == 1) with "
            << "generic state-vector access (ioStatesPtr() != nullptr). "
            << "Got " << (statesPtr ? statesPtr->size() : -1)
            << " integration point(s) for model '" << type() << "'."
            << exit(FatalError);
    }

    // stimPeriodS1 and beatComparisonInterval are ms; t and dt are s.
    const scalar checkpoint =
        (
            (stimulusProtocol().stimPeriodS1 > SMALL)
          ? stimulusProtocol().stimPeriodS1
          : beatComparisonInterval
        )*1e-3;

    if
    (
        !std::isfinite(dt) || dt <= 0 || !std::isfinite(checkpoint) || checkpoint <= 0
     || !std::isfinite(tolerance) || tolerance <= 0
     || !std::isfinite(absoluteTolerance) || absoluteTolerance < 0
     || minBeats < 1 || maxBeats <= minBeats
    )
    {
        FatalErrorInFunction
            << "Invalid pre-pacing interval, tolerance or beat limits. Require "
            << "positive dt, period and tolerance, absoluteTolerance >= 0 "
            << "and 1 <= minBeats < maxBeats for two consecutive checks."
            << exit(FatalError);
    }

    scalarField dummyVm(1, 0.0);
    scalarField dummyIm(1, 0.0);

    // Ionic state followed by the coupled system's state
    auto fullState = [&]() -> scalarField
    {
        // Re-read: batched models hand out a copy synced on access.
        const scalarField& ionicState = (*ioStatesPtr())[0];
        if (!coupling)
        {
            return ionicState;
        }
        const scalarField coupledState = coupling->state();
        scalarField s(ionicState.size() + coupledState.size());
        SubList<scalar>(s, ionicState.size()) = ionicState;
        SubList<scalar>(s, coupledState.size(), ionicState.size()) =
            coupledState;
        return s;
    };

    auto step = [&](const scalar t0, const scalar h)
    {
        if (coupling)
        {
            coupling->advance(t0, h, dummyVm, dummyIm);
        }
        else
        {
            advanceReaction(t0, h, dummyVm, dummyIm);
        }
    };

    // Every processor may pace its own single cell in parallel.
    OSstream& os =
        Pstream::parRun()
      ? static_cast<OSstream&>(Pout)
      : static_cast<OSstream&>(Info);

    scalarField previous(fullState());
    scalar t = 0.0;
    label consecutiveConverged = 0;

    for (label beat = 0; beat < maxBeats; ++beat)
    {
        // Absolute checkpoint times keep every comparison at the same phase.
        const scalar beatStart = t;
        const scalar beatEnd = scalar(beat + 1)*checkpoint;
        const label nFullSteps =
            label(std::floor((beatEnd - beatStart)/dt + 1e-9));

        for (label stepI = 0; stepI < nFullSteps; ++stepI)
        {
            step(t, dt);
            t = beatStart + scalar(stepI + 1)*dt;
        }

        const scalar remainder = beatEnd - t;
        if (remainder > SMALL)
        {
            step(t, remainder);
        }
        t = beatEnd;

        const scalarField current(fullState());

        scalar maxError = 0;
        label worst = 0;
        forAll(current, stateI)
        {
            const scalar a = previous[stateI];
            const scalar b = current[stateI];
            if (!std::isfinite(a) || !std::isfinite(b))
            {
                FatalErrorInFunction << "Non-finite pre-pacing state "
                    << stateI << " at beat " << beat + 1 << exit(FatalError);
            }

            const scalar scale = absoluteTolerance + tolerance*max(mag(a), mag(b));
            const scalar change = mag(b - a);
            // With a zero absolute tolerance, two exact zeros still agree.
            if (change > 0)
            {
                const scalar error = scale > 0 ? change/scale : GREAT;
                if (error > maxError)
                {
                    maxError = error;
                    worst = stateI;
                }
            }
        }

        if ((beat + 1) % 100 == 0 || beat + 1 == maxBeats)
        {
            os  << "prePaceToConvergence: " << type() << " beat "
                << (beat + 1) << ", maximum scaled state change "
                << maxError << " at ";
            if (worst < ioNumStates() && ioStateNames())
            {
                os << ioStateNames()[worst];
            }
            else
            {
                os << "state " << worst;
            }
            os << " (" << previous[worst] << " to " << current[worst] << ")" << endl;
        }
        previous = current;

        if (beat + 1 >= minBeats && maxError <= 1)
        {
            ++consecutiveConverged;
            if (consecutiveConverged >= 2)
            {
                os  << "prePaceToConvergence: " << type()
                    << " converged after " << (beat + 1)
                    << " beats (maximum scaled state change "
                    << maxError << " <= 1)"
                    << endl;
                return beat + 1;
            }
        }
        else
        {
            consecutiveConverged = 0;
        }
    }

    FatalErrorInFunction
        << "prePaceToConvergence: " << type() << " did not converge within "
        << maxBeats << " beats of " << checkpoint*1e3 << " ms (tolerance "
        << tolerance << "). Increase maxBeats, loosen tolerance, or check "
        << "for sustained alternans/instability at this pacing rate in "
        << "constant/prePacingProperties."
        << exit(FatalError);

    return maxBeats;
}
