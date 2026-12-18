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
    Self-derivatives of the fast calcium states of the Fabbri 2017 model.

Author
    Simao Nieto de Castro, UCD.
\*---------------------------------------------------------------------------*/

#ifndef Fabbri_2017FastStates_H
#define Fabbri_2017FastStates_H

#include "Fabbri_2017Names.H"
#include "StimulusProtocolPOD.H"

#include <cmath>

namespace Foam
{

struct FabbriFastStateDerivatives
{
    double Ca_i;
    double Ca_sub;
};


CARDIAC_HOST_DEVICE inline FabbriFastStateDerivatives
FabbriFastStateSelfDerivatives
(
    const double* __restrict__ CONSTANTS,
    const double s_Ca_i,
    const double s_Buffer_fCMi,
    const double s_Buffer_fCMs,
    const double s_Buffer_fTC,
    const double s_Buffer_fTMC,
    const double s_Buffer_fTMM,
    const double s_SR_O
)
{
    FabbriFastStateDerivatives d;

    const double dDiffusion = -1.0/CONSTANTS[AC_tau_dif_Ca];

    // SR uptake
    const double x = (CONSTANTS[AC_K_up] - s_Ca_i)/CONSTANTS[AC_slope_up];
    double dUptake = 0.0;
    if (x < 700.0)
    {
        const double e = std::exp(x);
        dUptake =
            CONSTANTS[AC_P_up]*e/((1.0 + e)*(1.0 + e))
           /CONSTANTS[AC_slope_up];
    }

    d.Ca_i =
        (
            dDiffusion*CONSTANTS[AC_V_sub]
          - dUptake*CONSTANTS[AC_V_nsr]
        )/CONSTANTS[AC_V_i]
      - CONSTANTS[AC_CM_tot]*CONSTANTS[AC_kf_CM]*(1.0 - s_Buffer_fCMi)
      - CONSTANTS[AC_TC_tot]*CONSTANTS[AC_kf_TC]*(1.0 - s_Buffer_fTC)
      - CONSTANTS[AC_TMC_tot]*CONSTANTS[AC_kf_TMC]
       *(1.0 - (s_Buffer_fTMC + s_Buffer_fTMM));

    d.Ca_sub =
      - CONSTANTS[AC_ks]*s_SR_O*CONSTANTS[AC_V_jsr]/CONSTANTS[AC_V_sub]
      + dDiffusion
      - CONSTANTS[AC_CM_tot]*CONSTANTS[AC_kf_CM]*(1.0 - s_Buffer_fCMs);

    return d;
}

} // End namespace Foam

#endif

// ************************************************************************* //
