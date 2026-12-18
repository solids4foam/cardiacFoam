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
    Self-derivatives of the fast calcium and IKr Markov states of TWorld 2025.

Author
    Simao Nieto de Castro, UCD.
\*---------------------------------------------------------------------------*/

#ifndef TWorld_2025FastStates_H
#define TWorld_2025FastStates_H

#include "TWorld_2025Names.H"
#include "StimulusProtocolPOD.H"

#include <cmath>

namespace Foam
{

struct TWorldFastStateDerivatives
{
    double caj;
    double casl;
    double casr;
    double buffers_Csqn;
    // Cross-derivatives of the SR calcium / calsequestrin pair
    double casr_buffers_Csqn;   // d(rate of casr)/d(buffers_Csqn)
    double buffers_Csqn_casr;   // d(rate of buffers_Csqn)/d(casr)
    double C0;
    double C1;
    double C2;
    double O;
    double I;
};


//- Transition rates of the IKr Markov chain (1/ms)
struct TWorldIKrRates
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


CARDIAC_HOST_DEVICE inline TWorldFastStateDerivatives
TWorldFastStateSelfDerivatives
(
    const double* __restrict__ CONSTANTS,
    const double s_cai,
    const double s_casr,
    const double s_caj,
    const double s_buffers_Csqn,
    const double s_buffers_SLLj,
    const double s_buffers_SLHj,
    const double s_buffers_SLLsl,
    const double s_buffers_SLHsl,
    const double s_ryr_O,
    const double s_ryr_O_p,
    const double s_camk_f_RyR,
    const double a_Vmax_mult,
    const double a_phosphorylationTotal,
    const TWorldIKrRates& ikr
)
{
    TWorldFastStateDerivatives d;

    // SR release
    const double release =
        CONSTANTS[AC_ks]
       *(s_ryr_O_p*s_camk_f_RyR + s_ryr_O*(1.0 - s_camk_f_RyR));

    // SR leak
    const double leakFactor =
        1.59306e-06*0.2144*std::exp(1.83*s_casr)*(1.0 + 2.0*s_camk_f_RyR);
    const double dLeak_dCasr = leakFactor*(1.0 + 1.83*(s_casr - s_caj));
    const double dLeak_dCaj = -leakFactor;

    // SERCA
    double dSerca_dCasr = 0.0;
    if (s_casr > 0.0)
    {
        const double h = CONSTANTS[AC_hillSRCaP];
        const double r = std::pow(s_casr/CONSTANTS[AC_Kmr], h);
        const double fNp = std::pow(s_cai/CONSTANTS[AC_Kmf], h);
        const double fP = std::pow(s_cai/CONSTANTS[AC_Kmf_p], h);
        const double denNp = 1.0 + fNp + r;
        const double denP = 1.0 + fP + r;
        const double scale =
            std::pow(CONSTANTS[AC_Q10SRCaP], CONSTANTS[AC_Qpow])
           *CONSTANTS[AC_Vmax_SRCaP]*a_Vmax_mult*h*r/s_casr;

        dSerca_dCasr =
           -scale
           *(
                (1.0 - a_phosphorylationTotal)*(1.0 + 2.0*fNp)/(denNp*denNp)
              + a_phosphorylationTotal*(1.0 + 2.0*fP)/(denP*denP)
            );
    }

    d.buffers_Csqn =
      -(CONSTANTS[AC_kon_csqn]*s_casr + CONSTANTS[AC_koff_csqn]);

    // The calsequestrin binding rate enters the casr rate with a minus sign
    d.buffers_Csqn_casr =
        CONSTANTS[AC_kon_csqn]*(CONSTANTS[AC_Bmax_Csqn] - s_buffers_Csqn);
    d.casr_buffers_Csqn = -d.buffers_Csqn;

    d.casr =
        dSerca_dCasr
      - dLeak_dCasr*CONSTANTS[AC_vmyo]/CONSTANTS[AC_vsr]
      - release
      - CONSTANTS[AC_kon_csqn]*(CONSTANTS[AC_Bmax_Csqn] - s_buffers_Csqn);

    // Approximation: the self-derivatives of caj and casl leave out the
    // dependence of the sarcolemmal calcium currents (ICaL, NCX, pump and
    // background, through ICa_tot_junc and ICa_tot_sl) on the state. They
    // are up to 40% (caj) and 4% (casl) from the full derivative. The
    // update stays consistent with any value here, and with the full
    // derivative peak Ca_i, and so the tension, changes by less than 0.03%
    // of its value up to 50 us steps (README.md).
    d.caj =
      - CONSTANTS[AC_J_ca_juncsl]/CONSTANTS[AC_vjunc]
      - CONSTANTS[AC_kon_sll]*(CONSTANTS[AC_Bmax_SLlowj] - s_buffers_SLLj)
      - CONSTANTS[AC_kon_slh]*(CONSTANTS[AC_Bmax_SLhighj] - s_buffers_SLHj)
      - release*CONSTANTS[AC_vsr]/CONSTANTS[AC_vjunc]
      + dLeak_dCaj*CONSTANTS[AC_vmyo]/CONSTANTS[AC_vjunc];

    d.casl =
      - (CONSTANTS[AC_J_ca_juncsl] + CONSTANTS[AC_J_ca_slmyo])
       /CONSTANTS[AC_vsl]
      - CONSTANTS[AC_kon_sll]*(CONSTANTS[AC_Bmax_SLlowsl] - s_buffers_SLLsl)
      - CONSTANTS[AC_kon_slh]*(CONSTANTS[AC_Bmax_SLhighsl] - s_buffers_SLHsl);

    // IKr chain
    d.C0 = -ikr.alpha;
    d.C1 = -(ikr.beta + CONSTANTS[AC_alpha_1]);
    d.C2 = -(CONSTANTS[AC_IKr_beta_1] + ikr.alpha_2 + ikr.alpha_C2ToI);
    d.O = -(ikr.beta_2 + ikr.alpha_i);
    d.I = -(ikr.beta_ItoC2 + ikr.beta_i);

    return d;
}

} // End namespace Foam

#endif

// ************************************************************************* //
