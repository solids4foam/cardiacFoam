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

#include "prePaceToConvergence.H"
#include "activeTensionModel.H"

// * * * * * * * * * * * * * * * Global Functions  * * * * * * * * * * * * * //

Foam::label Foam::prePaceToConvergence
(
    const ionicModel& cell,
    cellReaction& reaction,
    const activeTensionModel* tension,
    const scalar dt,
    const scalar tolerance,
    const scalar absoluteTolerance,
    const label minBeats,
    const label maxBeats,
    const scalar beatComparisonInterval
)
{
    const PtrList<scalarField>* statesPtr = cell.ioStatesPtr();

    if (!statesPtr || statesPtr->size() != 1)
    {
        FatalErrorInFunction
            << "prePaceToConvergence requires a single-integration-point "
            << "ionic model instance (nIntegrationPoints == 1) with "
            << "generic state-vector access (ioStatesPtr() != nullptr). "
            << "Got " << (statesPtr ? statesPtr->size() : -1)
            << " integration point(s) for model '" << cell.type() << "'."
            << exit(FatalError);
    }

    // stimPeriodS1 and beatComparisonInterval are ms; t and dt are s.
    const scalar checkpoint =
        (
            (cell.stimulusProtocol().stimPeriodS1 > SMALL)
          ? cell.stimulusProtocol().stimPeriodS1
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

    // Ionic state followed by the tension state
    auto fullState = [&]() -> scalarField
    {
        // Re-read: batched models hand out a copy synced on access.
        const scalarField& ionicState = (*cell.ioStatesPtr())[0];
        if (!tension)
        {
            return ionicState;
        }
        const scalarField coupledState = (*tension->states())[0];
        scalarField s(ionicState.size() + coupledState.size());
        SubList<scalar>(s, ionicState.size()) = ionicState;
        SubList<scalar>(s, coupledState.size(), ionicState.size()) =
            coupledState;
        return s;
    };

    auto step = [&](const scalar t0, const scalar h)
    {
        reaction.advance(t0, h, dummyVm, dummyIm);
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
            os  << "prePaceToConvergence: " << cell.type() << " beat "
                << (beat + 1) << ", maximum scaled state change "
                << maxError << " at ";
            if (worst < cell.ioNumStates() && cell.ioStateNames())
            {
                os << cell.ioStateNames()[worst];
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
                os  << "prePaceToConvergence: " << cell.type()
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
        << "prePaceToConvergence: " << cell.type() << " did not converge within "
        << maxBeats << " beats of " << checkpoint*1e3 << " ms (tolerance "
        << tolerance << "). Increase maxBeats, loosen tolerance, or check "
        << "for sustained alternans/instability at this pacing rate in "
        << "constant/prePacingProperties."
        << exit(FatalError);

    return maxBeats;
}


// ************************************************************************* //
