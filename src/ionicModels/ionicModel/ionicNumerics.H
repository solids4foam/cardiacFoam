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

/* Stable removable limits shared by scalar and host/device ionic equations. */
#ifndef ionicNumerics_H
#define ionicNumerics_H

#include "StimulusProtocolPOD.H"
#include <cmath>

namespace Foam
{

// Removable ratio used by shifted exponential channel-rate expressions.
CARDIAC_HOST_DEVICE inline double xOverExpm1(const double x)
{
    if (::fabs(x) < 1.0e-4)
    {
        const double x2 = x*x;
        return 1.0 - 0.5*x + x2*(1.0/12.0 - x2/720.0);
    }
    return x/(::exp(x)-1.0);
}

// GHK driving force z^2*vffrt*(inside*exp(z*vfrt)-outside)/(exp(z*vfrt)-1).
// Retain the established expression away from zero. Around zero, factor out
// x/(exp(x)-1) and evaluate its analytic series, including the exact limit.
CARDIAC_HOST_DEVICE inline double ghkDrivingForce
(
    const double vfrt,
    const double vffrt,
    const double z,
    const double faraday,
    const double inside,
    const double outside
)
{
    const double x = z*vfrt;
    if (::fabs(x) < 1.0e-4)
    {
        const double x2 = x*x;
        const double ratio =
            1.0 - 0.5*x + x2*(1.0/12.0 - x2/720.0);
        return z*faraday*ratio*(inside*::expm1(x) + (inside - outside));
    }
    return z*z*vffrt*(inside*::exp(x) - outside)/(::exp(x) - 1.0);
}

} // namespace Foam
#endif
