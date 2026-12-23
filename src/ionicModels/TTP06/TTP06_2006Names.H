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
    Index enums and function prototypes for the TTP06 2006 model.

Author
    Simao Nieto de Castro, UCD.
\*---------------------------------------------------------------------------*/

#pragma once
#include "stimulusIO.H"

enum STATES_INDEX {
    V,
    Xr1,
    Xr2,
    Xs,
    m,
    h,
    j,
    d,
    f,
    f2,
    fCass,
    s,
    r,
    Ca_i,
    Ca_SR,
    Ca_ss,
    R_prime,
    Na_i,
    K_i,
    NUM_STATES
};

enum ALGEBRAIC_INDEX {
    AV_i_CaL,
    AV_alpha_d,
    AV_beta_d,
    AV_d_inf,
    AV_gamma_d,
    AV_tau_d,
    AV_f2_inf,
    AV_tau_f2,
    AV_fCass_inf,
    AV_tau_fCass,
    AV_f_inf,
    AV_tau_f,
    AV_i_b_Ca,
    AV_Ca_i_bufc,
    AV_Ca_sr_bufsr,
    AV_Ca_ss_bufss,
    AV_O,
    AV_i_leak,
    AV_i_rel,
    AV_i_up,
    AV_i_xfer,
    AV_k1,
    AV_k2,
    AV_kcasr,
    AV_i_p_Ca,
    AV_i_Na,
    AV_alpha_h,
    AV_beta_h,
    AV_h_inf,
    AV_tau_h,
    AV_alpha_j,
    AV_beta_j,
    AV_j_inf,
    AV_tau_j,
    AV_alpha_m,
    AV_beta_m,
    AV_m_inf,
    AV_tau_m,
    AV_alpha_K1,
    AV_beta_K1,
    AV_i_K1,
    AV_xK1_inf,
    AV_i_p_K,
    AV_i_Kr,
    AV_alpha_xr1,
    AV_beta_xr1,
    AV_tau_xr1,
    AV_xr1_inf,
    AV_alpha_xr2,
    AV_beta_xr2,
    AV_tau_xr2,
    AV_xr2_inf,
    AV_E_Ca,
    AV_E_K,
    AV_E_Ks,
    AV_E_Na,
    AV_i_Ks,
    AV_alpha_xs,
    AV_beta_xs,
    AV_tau_xs,
    AV_xs_inf,
    AV_i_b_Na,
    AV_i_NaCa,
    AV_i_NaK,
    AV_i_to,
    AV_r_inf,
    AV_tau_r,
    AV_s_inf,
    AV_tau_s,
    Istim,
    Iion_cm,
    NUM_ALGEBRAIC
};

enum CONSTANTS_INDEX {
    AC_g_CaL,
    AC_g_bca,
    AC_Buf_c,
    AC_Tn_c_max,
    AC_Buf_sr,
    AC_Buf_ss,
    AC_Ca_o,
    AC_EC,
    AC_K_buf_c,
    AC_K_buf_sr,
    AC_K_buf_ss,
    AC_K_up,
    AC_V_leak,
    AC_V_rel,
    AC_V_sr,
    AC_V_ss,
    AC_V_xfer,
    AC_Vmax_up,
    AC_k1_prime,
    AC_k2_prime,
    AC_k3,
    AC_k4,
    AC_max_sr,
    AC_min_sr,
    AC_K_pCa,
    AC_g_pCa,
    AC_g_Na,
    AC_g_K1,
    AC_Cm,
    AC_F,
    AC_R,
    AC_T,
    AC_V_c,
    AC_K_o,
    AC_g_pK,
    AC_g_Kr,
    AC_P_kna,
    AC_g_Ks,
    AC_g_bna,
    AC_K_NaCa,
    AC_K_sat,
    AC_Km_Ca,
    AC_Km_Nai,
    AC_alpha,
    AC_gamma,
    AC_Na_o,
    AC_K_mNa,
    AC_K_mk,
    AC_P_NaK,
    AC_g_to,
    AC_sInfShift,
    AC_tauSGaussAmp,
    AC_tauSGaussShift,
    AC_tauSGaussWidth,
    AC_tauSSigmoidAmp,
    AC_tauSOffset,
    AC_tauF2GaussAmp,
    AC_tauF2GaussShift,
    AC_tauF2GaussWidth,
    AC_tauF2SigmoidAmp,
    NUM_CONSTANTS
};


void
TTP06initConsts(double* CONSTANTS, double* RATES, double* STATES, int tissueFlag, const Foam::dictionary& stimulus);

//- troponinBindingRate is a tension model's troponin binding rate (1/ms)
//  with troponin feedback, else null
void
TTP06computeVariables(double VOI, double* CONSTANTS, double* RATES, double* STATES, double* ALGEBRAIC, bool solveVmWithinODESolver, const Foam::StimulusProtocol& stimulus, const double* troponinBindingRate = nullptr);
