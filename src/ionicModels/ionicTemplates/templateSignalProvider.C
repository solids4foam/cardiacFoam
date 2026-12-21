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

#include "templateSignalProvider.H"

namespace Foam
{

namespace
{

const volScalarField& lookupActivationTime(const fvMesh& mesh)
{
    if (!mesh.foundObject<volScalarField>("activationTime"))
    {
        FatalErrorInFunction
            << "Template signals need an activationTime field on mesh "
            << mesh.name() << "." << exit(FatalError);
    }
    return mesh.lookupObject<volScalarField>("activationTime");
}

} // End unnamed namespace


templateSignalProvider::templateSignalProvider
(
    const fvMesh& mesh,
    const dictionary& templatesDict,
    const dictionary* heterogeneityDictPtr
)
:
    activationTime_(&lookupActivationTime(mesh).primitiveField()),
    clock_(&mesh.time().value()),
    templates_(),
    weights_()
{
    ionicTemplates::generateWithWeights
    (
        mesh, templatesDict, heterogeneityDictPtr, templates_, weights_
    );
}


templateSignalProvider::templateSignalProvider
(
    const List<ionicTemplates::DynamicTemplate>& templates,
    const List<scalarField>& weights,
    const scalarField* activationTime,
    const scalar* clock
)
:
    activationTime_(activationTime),
    clock_(clock),
    templates_(templates),
    weights_(weights)
{}


scalar templateSignalProvider::interpolate
(
    scalar localTime,
    const scalar* times,
    const scalar* values,
    label numSamples
)
{
    if (numSamples < 2) return 0.0;
    if (localTime <= times[0]) return values[0];
    if (localTime >= times[numSamples - 1]) return values[numSamples - 1];

    // Direct index for a uniform time step, a bisection where it is not
    const scalar dt = times[1] - times[0];
    label lo = static_cast<label>((localTime - times[0]) / dt);

    if (lo < 0) lo = 0;
    if (lo >= numSamples - 1) lo = numSamples - 2;

    if (localTime < times[lo] || localTime > times[lo + 1])
    {
        label hi = numSamples - 1;
        lo = 0;
        while (hi - lo > 1)
        {
            const label mid = (lo + hi)/2;
            if (times[mid] <= localTime) lo = mid;
            else hi = mid;
        }
    }

    const scalar alpha =
        (localTime - times[lo])/(times[lo + 1] - times[lo]);

    return (1.0 - alpha)*values[lo] + alpha*values[lo + 1];
}


scalar templateSignalProvider::interpolateSlope
(
    scalar localTime,
    const scalar* times,
    const scalar* values,
    label numSamples
)
{
    if (numSamples < 2) return 0.0;
    if (localTime <= times[0]) return 0.0;
    if (localTime >= times[numSamples - 1]) return 0.0;

    const scalar dt = times[1] - times[0];
    label lo = static_cast<label>((localTime - times[0]) / dt);

    if (lo < 0) lo = 0;
    if (lo >= numSamples - 1) lo = numSamples - 2;

    if (localTime < times[lo] || localTime > times[lo + 1])
    {
        label hi = numSamples - 1;
        lo = 0;
        while (hi - lo > 1)
        {
            const label mid = (lo + hi)/2;
            if (times[mid] <= localTime) lo = mid;
            else hi = mid;
        }
    }

    return (values[lo + 1] - values[lo])/(times[lo + 1] - times[lo]);
}


scalar templateSignalProvider::localTime(const label i) const
{
    const scalar tau = (*activationTime_)[i];
    return tau < 0 ? -GREAT : *clock_ - tau;
}


scalar templateSignalProvider::regionValue
(
    const label r,
    const CouplingSignal s,
    const scalar localTime
) const
{
    const scalarField& values = series(r, s);
    return interpolate
    (
        localTime, templates_[r].times.cdata(), values.cdata(), values.size()
    );
}


scalar templateSignalProvider::regionSlope
(
    const label r,
    const CouplingSignal s,
    const scalar localTime
) const
{
    const scalarField& values = series(r, s);
    return interpolateSlope
    (
        localTime, templates_[r].times.cdata(), values.cdata(), values.size()
    );
}


scalar templateSignalProvider::value
(
    const label i,
    const CouplingSignal s,
    const scalar localTime
) const
{
    scalar sum = 0;
    forAll(templates_, r)
    {
        const scalar w = weights_[r][i];
        if (w != 0)
        {
            sum += w*regionValue(r, s, localTime);
        }
    }
    return sum;
}


scalar templateSignalProvider::slope
(
    const label i,
    const CouplingSignal s,
    const scalar localTime
) const
{
    scalar sum = 0;
    forAll(templates_, r)
    {
        const scalar w = weights_[r][i];
        if (w != 0)
        {
            sum += w*regionSlope(r, s, localTime);
        }
    }
    return sum;
}


scalar templateSignalProvider::signal
(
    const label i,
    const CouplingSignal s
) const
{
    if (!hasSignal(s))
    {
        FatalErrorInFunction
            << "The templates hold no " << couplingSignalName(s)
            << exit(FatalError);
    }

    return value(i, s, localTime(i));
}

} // End namespace Foam

// ************************************************************************* //
