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
    Rush-Larsen update of one gate, shared by host and device code.

    With the voltage frozen over a step, a gate obeys
        dy/dt = (steadyState - y)/tau,
    whose exact solution over dt is
        y + (steadyState - y)*(1 - exp(-dt/tau)).
    tau = 0 is the instantaneous limit: the gate takes its steady state.
    tau = +inf leaves the gate unchanged. A negative or NaN tau, or a
    non-finite steady state, does not define this update.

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


//- Exact solution of dy/dt = (steadyState - y)/tau over dt;
//  steadyState when tau = 0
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

} // End namespace Foam

#endif

// ************************************************************************* //
