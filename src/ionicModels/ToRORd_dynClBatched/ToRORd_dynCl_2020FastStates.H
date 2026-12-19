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
    Self-derivatives of the IKr Markov chain of the ToR-ORd 2020 model.

Author
    Simao Nieto de Castro, UCD.
\*---------------------------------------------------------------------------*/

#ifndef ToRORd_dynCl_2020FastStates_H
#define ToRORd_dynCl_2020FastStates_H

#include "ToRORd_dynCl_2020Names.H"
#include "StimulusProtocolPOD.H"

namespace Foam
{

struct ToRORdIKrChainDerivatives
{
    double C1;
    double C2;
    double C3;
    double O;
    double I;
};


//- Voltage-dependent transition rates of the IKr Markov chain (1/ms)
struct ToRORdIKrRates
{
    double alpha;
    double beta;
    double alpha_2;
    double beta_2;
    double alpha_i;
    double beta_i;
    double alpha_C2ToI;
    double beta_ItoC2;
};


CARDIAC_HOST_DEVICE inline ToRORdIKrChainDerivatives
ToRORdIKrChainSelfDerivatives
(
    const double* __restrict__ CONSTANTS,
    const ToRORdIKrRates& ikr
)
{
    ToRORdIKrChainDerivatives d;

    d.C3 = -ikr.alpha;
    d.C2 = -(ikr.beta + CONSTANTS[AC_alpha_1]);
    d.C1 = -(CONSTANTS[AC_beta_1] + ikr.alpha_2 + ikr.alpha_C2ToI);
    d.O = -(ikr.beta_2 + ikr.alpha_i);
    d.I = -(ikr.beta_ItoC2 + ikr.beta_i);

    return d;
}

} // End namespace Foam

#endif

// ************************************************************************* //
