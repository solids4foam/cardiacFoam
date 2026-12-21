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
    Self-derivatives of the fast calcium states of the Grandi 2011 model.

Author
    Simao Nieto de Castro, UCD.
\*---------------------------------------------------------------------------*/

#ifndef Grandi_2011FastStates_H
#define Grandi_2011FastStates_H

#include "Grandi_2011Names.H"
#include "StimulusProtocolPOD.H"

#include <cmath>

namespace Foam
{

struct GrandiFastStateDerivatives
{
    double Ca_jn;
    double Ca_sl;
    double Ca_sr;
    double Csqn;

    // Cross-derivatives of the SR calcium / calsequestrin pair
    double Ca_sr_Csqn;   // d(rate of Ca_sr)/d(Csqn)
    double Csqn_Ca_sr;   // d(rate of Csqn)/d(Ca_sr)
};


CARDIAC_HOST_DEVICE inline GrandiFastStateDerivatives
GrandiFastStateSelfDerivatives
(
    const double* __restrict__ CONSTANTS,
    const double s_Ca_i,
    const double s_Ca_sr,
    const double s_Csqn,
    const double s_buffCa_SLL_jn,
    const double s_buffCa_SLH_jn,
    const double s_buffCa_SLL_sl,
    const double s_buffCa_SLH_sl,
    const double s_ryr_o
)
{
    GrandiFastStateDerivatives d;

    // SR release and leak
    const double release = CONSTANTS[AC_ks]*s_ryr_o;
    const double leak =
        (1.0 + 0.25*CONSTANTS[AC_AF])*CONSTANTS[AC_J_SR_leak_max];

    // Calsequestrin binding
    const double dCsqnBinding_dCa_sr =
        CONSTANTS[AC_kon_csqn]*(CONSTANTS[AC_Bmax_Csqn] - s_Csqn);

    // SERCA
    double dSerca_dCa_sr = 0.0;
    if (s_Ca_sr > 0.0)
    {
        const double h = CONSTANTS[AC_hillSRCaP];
        const double f = std::pow(s_Ca_i/CONSTANTS[AC_Kmf], h);
        const double r = std::pow(s_Ca_sr/CONSTANTS[AC_Kmr], h);
        const double den = 1.0 + f + r;
        dSerca_dCa_sr =
           -std::pow(CONSTANTS[AC_Q10SRCaP], CONSTANTS[AC_Q])
           *CONSTANTS[AC_Vmax_SRCaP]
           *(1.0 + 2.0*f)/(den*den)
           *h*r/s_Ca_sr;
    }

    d.Csqn =
      -(CONSTANTS[AC_kon_csqn]*s_Ca_sr + CONSTANTS[AC_koff_csqn]);

    // The calsequestrin binding rate enters the Ca_sr rate with a minus sign
    d.Csqn_Ca_sr = dCsqnBinding_dCa_sr;
    d.Ca_sr_Csqn = -d.Csqn;

    d.Ca_sr =
        dSerca_dCa_sr
      - leak*CONSTANTS[AC_Vmyo]/CONSTANTS[AC_Vsr]
      - release
      - dCsqnBinding_dCa_sr;

    d.Ca_jn =
      - CONSTANTS[AC_JCa_jnsl]/CONSTANTS[AC_Vjn]
      - CONSTANTS[AC_kon_sll]*(CONSTANTS[AC_Bmax_SLlowj] - s_buffCa_SLL_jn)
      - CONSTANTS[AC_kon_slh]*(CONSTANTS[AC_Bmax_SLhighj] - s_buffCa_SLH_jn)
      - release*CONSTANTS[AC_Vsr]/CONSTANTS[AC_Vjn]
      - leak*CONSTANTS[AC_Vmyo]/CONSTANTS[AC_Vjn];

    d.Ca_sl =
      - (CONSTANTS[AC_JCa_jnsl] + CONSTANTS[AC_JCa_slmyo])/CONSTANTS[AC_Vsl]
      - CONSTANTS[AC_kon_sll]*(CONSTANTS[AC_Bmax_SLlowsl] - s_buffCa_SLL_sl)
      - CONSTANTS[AC_kon_slh]*(CONSTANTS[AC_Bmax_SLhighsl] - s_buffCa_SLH_sl);

    return d;
}

} // End namespace Foam

#endif

// ************************************************************************* //
