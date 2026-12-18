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

Description
    Rush-Larsen and exponential state updates shared by host and device code.

Author
    Simao Nieto de Castro, UCD.
\*---------------------------------------------------------------------------*/

#ifndef rushLarsenUpdate_H
#define rushLarsenUpdate_H

#include "StimulusProtocolPOD.H"

#include <cmath>

namespace Foam
{

//- Whether (tau, steadyState) define a Rush-Larsen update
template<class Scalar>
CARDIAC_HOST_DEVICE inline bool validRushLarsenParameters
(
    const Scalar tau,
    const Scalar steadyState
)
{
#ifdef __CUDA_ARCH__
    return tau >= Scalar(0) && ::isfinite(steadyState);
#else
    return tau >= Scalar(0) && std::isfinite(steadyState);
#endif
}


//- Exact gate update over dt; the steady state when tau = 0
template<class Scalar>
CARDIAC_HOST_DEVICE inline Scalar rushLarsenStep
(
    const Scalar y,
    const Scalar steadyState,
    const Scalar tau,
    const Scalar dt
)
{
#ifdef __CUDA_ARCH__
    return
        (tau > Scalar(0))
      ? steadyState + (y - steadyState)*::exp(-dt/tau)
      : steadyState;
#else
    return
        (tau > Scalar(0))
      ? steadyState + (y - steadyState)*std::exp(-dt/tau)
      : steadyState;
#endif
}


//- Exponential update of a state from its rate and self-derivative
template<class Scalar>
CARDIAC_HOST_DEVICE inline Scalar exponentialStep
(
    const Scalar y,
    const Scalar rate,
    const Scalar selfDerivative,
    const Scalar dt
)
{
    const Scalar z = selfDerivative*dt;
#ifdef __CUDA_ARCH__
    const Scalar phi =
        (::fabs(z) < Scalar(1e-8)) ? Scalar(1) + Scalar(0.5)*z : ::expm1(z)/z;
#else
    const Scalar phi =
        (std::fabs(z) < Scalar(1e-8))
      ? Scalar(1) + Scalar(0.5)*z
      : std::expm1(z)/z;
#endif
    return y + dt*rate*phi;
}


//- Linearly implicit Euler step of two coupled states a and b,
//      (I - dt J) dy = dt r,
//  with r their rates and J the 2x2 Jacobian of the rates with respect to
//  the two states. The exchange between the two states stays balanced,
//  which separate exponential updates do not keep. Forward Euler when the
//  system cannot be solved.
template<class Scalar>
CARDIAC_HOST_DEVICE inline void coupledPairStep
(
    Scalar& ya,
    Scalar& yb,
    const Scalar ra,
    const Scalar rb,
    const Scalar jaa,
    const Scalar jab,
    const Scalar jba,
    const Scalar jbb,
    const Scalar dt
)
{
    const Scalar A = Scalar(1) - dt*jaa;
    const Scalar B = -dt*jab;
    const Scalar C = -dt*jba;
    const Scalar D = Scalar(1) - dt*jbb;
    const Scalar det = A*D - B*C;
#ifdef __CUDA_ARCH__
    const bool solvable = ::isfinite(det) && det != Scalar(0);
#else
    const bool solvable = std::isfinite(det) && det != Scalar(0);
#endif
    if (solvable)
    {
        ya += dt*(D*ra - B*rb)/det;
        yb += dt*(A*rb - C*ra)/det;
    }
    else
    {
        ya += dt*ra;
        yb += dt*rb;
    }
}

} // End namespace Foam

#endif

// ************************************************************************* //
