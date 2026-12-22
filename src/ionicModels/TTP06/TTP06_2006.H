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
    Self-contained ODE equations for the ten Tusscher-Panfilov 2006
    ventricular model. Converted from CellML.

Author
    Simao Nieto de Castro, UCD.
\*---------------------------------------------------------------------------*/

#pragma once

#include "TTP06_2006Names.H"
#include "stimulusIO.H"
#include "ionicNumerics.H"
#include "safeSigmoid.H"
#include <cmath>

static const char* TTP06STATES_NAMES[NUM_STATES] = {
    "V", // mV
    "Xr1",
    "Xr2",
    "Xs",
    "m",
    "h",
    "j",
    "d",
    "f",
    "f2",
    "fCass",
    "s",
    "r",
    "Ca_i", // mM
    "Ca_SR", // mM
    "Ca_ss", // mM
    "R_prime",
    "Na_i", // mM
    "K_i" // mM
};

static const char* TTP06ALGEBRAIC_NAMES[NUM_ALGEBRAIC] = {
    "AV_i_CaL",
    "AV_alpha_d",
    "AV_beta_d",
    "AV_d_inf",
    "AV_gamma_d",
    "AV_tau_d",
    "AV_f2_inf",
    "AV_tau_f2",
    "AV_fCass_inf",
    "AV_tau_fCass",
    "AV_f_inf",
    "AV_tau_f",
    "AV_i_b_Ca",
    "AV_Ca_i_bufc",
    "AV_Ca_sr_bufsr",
    "AV_Ca_ss_bufss",
    "AV_O",
    "AV_i_leak",
    "AV_i_rel",
    "AV_i_up",
    "AV_i_xfer",
    "AV_k1",
    "AV_k2",
    "AV_kcasr",
    "AV_i_p_Ca",
    "AV_i_Na",
    "AV_alpha_h",
    "AV_beta_h",
    "AV_h_inf",
    "AV_tau_h",
    "AV_alpha_j",
    "AV_beta_j",
    "AV_j_inf",
    "AV_tau_j",
    "AV_alpha_m",
    "AV_beta_m",
    "AV_m_inf",
    "AV_tau_m",
    "AV_alpha_K1",
    "AV_beta_K1",
    "AV_i_K1",
    "AV_xK1_inf",
    "AV_i_p_K",
    "AV_i_Kr",
    "AV_alpha_xr1",
    "AV_beta_xr1",
    "AV_tau_xr1",
    "AV_xr1_inf",
    "AV_alpha_xr2",
    "AV_beta_xr2",
    "AV_tau_xr2",
    "AV_xr2_inf",
    "AV_E_Ca",
    "AV_E_K",
    "AV_E_Ks",
    "AV_E_Na",
    "AV_i_Ks",
    "AV_alpha_xs",
    "AV_beta_xs",
    "AV_tau_xs",
    "AV_xs_inf",
    "AV_i_b_Na",
    "AV_i_NaCa",
    "AV_i_NaK",
    "AV_i_to",
    "AV_r_inf",
    "AV_tau_r",
    "AV_s_inf",
    "AV_tau_s",
    "Istim",
    "Iion_cm"
};

static const char* TTP06CONSTANTS_NAMES[NUM_CONSTANTS] = {
    "AC_g_CaL",
    "AC_g_bca",
    "AC_Buf_c",
    "AC_Tn_c_max",
    "AC_Buf_sr",
    "AC_Buf_ss",
    "AC_Ca_o",
    "AC_EC",
    "AC_K_buf_c",
    "AC_K_buf_sr",
    "AC_K_buf_ss",
    "AC_K_up",
    "AC_V_leak",
    "AC_V_rel",
    "AC_V_sr",
    "AC_V_ss",
    "AC_V_xfer",
    "AC_Vmax_up",
    "AC_k1_prime",
    "AC_k2_prime",
    "AC_k3",
    "AC_k4",
    "AC_max_sr",
    "AC_min_sr",
    "AC_K_pCa",
    "AC_g_pCa",
    "AC_g_Na",
    "AC_g_K1",
    "AC_Cm",
    "AC_F",
    "AC_R",
    "AC_T",
    "AC_V_c",
    "AC_K_o",
    "AC_g_pK",
    "AC_g_Kr",
    "AC_P_kna",
    "AC_g_Ks",
    "AC_g_bna",
    "AC_K_NaCa",
    "AC_K_sat",
    "AC_Km_Ca",
    "AC_Km_Nai",
    "AC_alpha",
    "AC_gamma",
    "AC_Na_o",
    "AC_K_mNa",
    "AC_K_mk",
    "AC_P_NaK",
    "AC_g_to",
    "AC_sInfShift",
    "AC_tauSGaussAmp",
    "AC_tauSGaussShift",
    "AC_tauSGaussWidth",
    "AC_tauSSigmoidAmp",
    "AC_tauSOffset",
    "AC_tauF2GaussAmp",
    "AC_tauF2GaussShift",
    "AC_tauF2GaussWidth",
    "AC_tauF2SigmoidAmp"
};

static inline const Foam::HashTable<Foam::wordList>&
TTP06DependencyMap()
{
    static const Foam::HashTable<Foam::wordList> dep
    (
        {
            {"INa", Foam::wordList({"AV_i_Na","m","h","j","AV_m_inf","AV_h_inf","AV_j_inf","AV_tau_m","AV_tau_h","AV_tau_j"})},
            {"I_Na", Foam::wordList({"AV_i_Na","m","h","j","AV_m_inf","AV_h_inf","AV_j_inf","AV_tau_m","AV_tau_h","AV_tau_j"})},
            {"ICaL", Foam::wordList({"AV_i_CaL","d","f","f2","fCass","AV_d_inf","AV_f_inf","AV_f2_inf","AV_fCass_inf","AV_tau_d","AV_tau_f","AV_tau_f2","AV_tau_fCass"})},
            {"I_CaL", Foam::wordList({"AV_i_CaL","d","f","f2","fCass","AV_d_inf","AV_f_inf","AV_f2_inf","AV_fCass_inf","AV_tau_d","AV_tau_f","AV_tau_f2","AV_tau_fCass"})},
            {"Ito", Foam::wordList({"AV_i_to","r","s","AV_r_inf","AV_s_inf","AV_tau_r","AV_tau_s"})},
            {"I_to", Foam::wordList({"AV_i_to","r","s","AV_r_inf","AV_s_inf","AV_tau_r","AV_tau_s"})},
            {"IKr", Foam::wordList({"AV_i_Kr","Xr1","Xr2","AV_xr1_inf","AV_xr2_inf","AV_tau_xr1","AV_tau_xr2"})},
            {"I_Kr", Foam::wordList({"AV_i_Kr","Xr1","Xr2","AV_xr1_inf","AV_xr2_inf","AV_tau_xr1","AV_tau_xr2"})},
            {"IKs", Foam::wordList({"AV_i_Ks","Xs","AV_xs_inf","AV_tau_xs"})},
            {"I_Ks", Foam::wordList({"AV_i_Ks","Xs","AV_xs_inf","AV_tau_xs"})},
            {"IK1", Foam::wordList({"AV_i_K1","AV_xK1_inf"})},
            {"I_K1", Foam::wordList({"AV_i_K1","AV_xK1_inf"})},
            {"INaK", Foam::wordList({"AV_i_NaK"})},
            {"I_NaK", Foam::wordList({"AV_i_NaK"})},
            {"INaCa", Foam::wordList({"AV_i_NaCa"})},
            {"I_NaCa", Foam::wordList({"AV_i_NaCa"})},
            {"IbNa", Foam::wordList({"AV_i_b_Na"})},
            {"I_bNa", Foam::wordList({"AV_i_b_Na"})},
            {"IbCa", Foam::wordList({"AV_i_b_Ca"})},
            {"I_bCa", Foam::wordList({"AV_i_b_Ca"})},
            {"IpCa", Foam::wordList({"AV_i_p_Ca"})},
            {"I_pCa", Foam::wordList({"AV_i_p_Ca"})},
            {"IpK", Foam::wordList({"AV_i_p_K"})},
            {"I_pK", Foam::wordList({"AV_i_p_K"})},
            {"Iion", Foam::wordList({"AV_i_K1","AV_i_to","AV_i_Kr","AV_i_Ks","AV_i_CaL","AV_i_NaK","AV_i_Na","AV_i_b_Na","AV_i_NaCa","AV_i_b_Ca","AV_i_p_K","AV_i_p_Ca","Iion_cm"})},
            {"Iion_cm", Foam::wordList({"AV_i_K1","AV_i_to","AV_i_Kr","AV_i_Ks","AV_i_CaL","AV_i_NaK","AV_i_Na","AV_i_b_Na","AV_i_NaCa","AV_i_b_Ca","AV_i_p_K","AV_i_p_Ca","Iion_cm"})},
            {"I_ion", Foam::wordList({"AV_i_K1","AV_i_to","AV_i_Kr","AV_i_Ks","AV_i_CaL","AV_i_NaK","AV_i_Na","AV_i_b_Na","AV_i_NaCa","AV_i_b_Ca","AV_i_p_K","AV_i_p_Ca","Iion_cm"})}
        }
    );

    return dep;
}


inline Foam::scalar computeIstim
(
    Foam::scalar t,
    const Foam::StimulusProtocol& stimulus
)
{
    return Foam::stimulusIO::computeStimulus(t, stimulus);
}

inline Foam::scalar tissueSelect
(
    const Foam::label tissueFlag,
    const Foam::scalar v1,
    const Foam::scalar v2,
    const Foam::scalar v3
)
{
    return (tissueFlag == 3) ? v1 :
           (tissueFlag == 2) ? v2 : v3;
}

inline void
TTP06initConsts(double* CONSTANTS, double* RATES, double* STATES, int tissueFlag, const Foam::dictionary& stimulus)
{
    /* calcium_pump_current */
    CONSTANTS[AC_K_pCa] = 0.0005;
    CONSTANTS[AC_g_pCa] = 0.1238;

    /* L_type_Ca_current */
    CONSTANTS[AC_g_CaL] = 3.98e-05;

    /* calcium_background_current */
    CONSTANTS[AC_g_bca] = 0.000592;

    /* calcium_dynamics */
    CONSTANTS[AC_Buf_c] = 0.2;
    CONSTANTS[AC_Tn_c_max] = 0.07;
    CONSTANTS[AC_Buf_sr] = 10.0;
    CONSTANTS[AC_Buf_ss] = 0.4;
    CONSTANTS[AC_Ca_o] = 2.0;
    CONSTANTS[AC_EC] = 1.5;
    CONSTANTS[AC_K_buf_c] = 0.001;
    CONSTANTS[AC_K_buf_sr] = 0.3;
    CONSTANTS[AC_K_buf_ss] = 0.00025;
    CONSTANTS[AC_K_up] = 0.00025;
    CONSTANTS[AC_V_leak] = 0.00036;
    CONSTANTS[AC_V_rel] = 0.102;
    CONSTANTS[AC_V_sr] = 0.001094;
    CONSTANTS[AC_V_ss] = 5.468e-05;
    CONSTANTS[AC_V_xfer] = 0.0038;
    CONSTANTS[AC_Vmax_up] = 0.006375;
    CONSTANTS[AC_k1_prime] = 0.15;
    CONSTANTS[AC_k2_prime] = 0.045;
    CONSTANTS[AC_k3] = 0.06;
    CONSTANTS[AC_k4] = 0.005;
    CONSTANTS[AC_max_sr] = 2.5;
    CONSTANTS[AC_min_sr] = 1.0;

    /* fast_sodium_current */
    CONSTANTS[AC_g_Na] = 14.838;

    /* inward_rectifier_potassium_current */
    CONSTANTS[AC_g_K1] = 5.405;

    /* membrane */
    CONSTANTS[AC_Cm] = 0.185;
    CONSTANTS[AC_F] = 96485.3415;
    CONSTANTS[AC_R] = 8314.472;
    CONSTANTS[AC_T] = 310.0;
    CONSTANTS[AC_V_c] = 0.016404;

    /* potassium_dynamics */
    CONSTANTS[AC_K_o] = 5.4;

    /* potassium_pump_current */
    CONSTANTS[AC_g_pK] = 0.0146;

    /* rapid_time_dependent_potassium_current */
    CONSTANTS[AC_g_Kr] = 0.153;

    /* reversal_potentials */
    CONSTANTS[AC_P_kna] = 0.03;

    /* slow_time_dependent_potassium_current */
    CONSTANTS[AC_g_Ks] = tissueSelect(tissueFlag, 0.392, 0.098, 0.392);

    /* sodium_background_current */
    CONSTANTS[AC_g_bna] = 0.00029;

    /* sodium_calcium_exchanger_current */
    CONSTANTS[AC_K_NaCa] = 1000.0;
    CONSTANTS[AC_K_sat] = 0.1;
    CONSTANTS[AC_Km_Ca] = 1.38;
    CONSTANTS[AC_Km_Nai] = 87.5;
    CONSTANTS[AC_alpha] = 2.5;
    CONSTANTS[AC_gamma] = 0.35;

    /* sodium_dynamics */
    CONSTANTS[AC_Na_o] = 140.0;

    /* sodium_potassium_pump_current */
    CONSTANTS[AC_K_mNa] = 40.0;
    CONSTANTS[AC_K_mk] = 1.0;
    CONSTANTS[AC_P_NaK] = 2.724;

    /* transient_outward_current */
    CONSTANTS[AC_g_to] = tissueSelect(tissueFlag, 0.073, 0.294, 0.294);

    /* s gate */
    CONSTANTS[AC_sInfShift] = tissueSelect(tissueFlag, 28.0, 20.0, 20.0);
    CONSTANTS[AC_tauSGaussAmp] = tissueSelect(tissueFlag, 1000.0, 85.0, 85.0);
    CONSTANTS[AC_tauSGaussShift] = tissueSelect(tissueFlag, 67.0, 45.0, 45.0);
    CONSTANTS[AC_tauSGaussWidth] = tissueSelect(tissueFlag, 1000.0, 320.0, 320.0);
    CONSTANTS[AC_tauSSigmoidAmp] = tissueSelect(tissueFlag, 0.0, 5.0, 5.0);
    CONSTANTS[AC_tauSOffset] = tissueSelect(tissueFlag, 8.0, 3.0, 3.0);

    /* f2 gate: published values, the CellML files differ (see README.md) */
    CONSTANTS[AC_tauF2GaussAmp] = 600.0;
    CONSTANTS[AC_tauF2GaussShift] = 25.0;
    CONSTANTS[AC_tauF2GaussWidth] = 170.0;
    CONSTANTS[AC_tauF2SigmoidAmp] = 16.0;

    /* initial states of the CellML files */
    STATES[V] = tissueSelect(tissueFlag, -86.709, -85.423, -85.23);
    STATES[Xr1] = tissueSelect(tissueFlag, 0.00448, 0.0165, 0.00621);
    STATES[Xr2] = tissueSelect(tissueFlag, 0.476, 0.473, 0.4712);
    STATES[Xs] = tissueSelect(tissueFlag, 0.0087, 0.0174, 0.0095);
    STATES[m] = tissueSelect(tissueFlag, 0.00155, 0.00165, 0.00172);
    STATES[h] = tissueSelect(tissueFlag, 0.7573, 0.749, 0.7444);
    STATES[j] = tissueSelect(tissueFlag, 0.7225, 0.6788, 0.7045);
    STATES[d] = tissueSelect(tissueFlag, 3.164e-05, 3.288e-05, 3.373e-05);
    STATES[f] = tissueSelect(tissueFlag, 0.8009, 0.7026, 0.7888);
    STATES[f2] = tissueSelect(tissueFlag, 0.9778, 0.9526, 0.9755);
    STATES[fCass] = tissueSelect(tissueFlag, 0.9953, 0.9942, 0.9953);
    STATES[s] = tissueSelect(tissueFlag, 0.3212, 0.999998, 0.999998);
    STATES[r] = tissueSelect(tissueFlag, 2.235e-08, 2.347e-08, 2.42e-08);
    STATES[Ca_i] = tissueSelect(tissueFlag, 0.00013, 0.000153, 0.000126);
    STATES[Ca_SR] = tissueSelect(tissueFlag, 3.715, 4.272, 3.64);
    STATES[Ca_ss] = tissueSelect(tissueFlag, 0.00036, 0.00042, 0.00036);
    STATES[R_prime] = tissueSelect(tissueFlag, 0.9068, 0.8978, 0.9073);
    STATES[Na_i] = tissueSelect(tissueFlag, 10.355, 10.132, 8.604);
    STATES[K_i] = tissueSelect(tissueFlag, 138.4, 138.52, 136.89);
}


inline void
TTP06computeVariables(double VOI, double* CONSTANTS, double* RATES, double* STATES, double* ALGEBRAIC, bool solveVmWithinODESolver, const Foam::StimulusProtocol& stimulus, const double* troponinBindingRate)
{
    ALGEBRAIC[Istim] = computeIstim(VOI, stimulus);

    /* L_type_Ca_current_d_gate */
    ALGEBRAIC[AV_alpha_d] = divOnePlusExp(1.4, (-35.0 - STATES[V]) / 13.0) + 0.25;
    ALGEBRAIC[AV_beta_d] = divOnePlusExp(1.4, (STATES[V] + 5.0) / 5.0);
    ALGEBRAIC[AV_d_inf] = divOnePlusExp(1.0, (-8.0 - STATES[V]) / 7.5);
    ALGEBRAIC[AV_gamma_d] = divOnePlusExp(1.0, (50.0 - STATES[V]) / 20.0);
    ALGEBRAIC[AV_tau_d] = ALGEBRAIC[AV_alpha_d] * ALGEBRAIC[AV_beta_d] + ALGEBRAIC[AV_gamma_d];
    RATES[d] = (ALGEBRAIC[AV_d_inf] - STATES[d]) / ALGEBRAIC[AV_tau_d];

    /* L_type_Ca_current_f2_gate */
    ALGEBRAIC[AV_f2_inf] = divOnePlusExp(0.67, (STATES[V] + 35.0) / 7.0) + 0.33;
    ALGEBRAIC[AV_tau_f2] = CONSTANTS[AC_tauF2GaussAmp] * exp(-pow(STATES[V] + CONSTANTS[AC_tauF2GaussShift], 2.0) / CONSTANTS[AC_tauF2GaussWidth]) + divOnePlusExp(31.0, (25.0 - STATES[V]) / 10.0) + divOnePlusExp(CONSTANTS[AC_tauF2SigmoidAmp], (STATES[V] + 30.0) / 10.0);
    RATES[f2] = (ALGEBRAIC[AV_f2_inf] - STATES[f2]) / ALGEBRAIC[AV_tau_f2];

    /* L_type_Ca_current_fCass_gate */
    ALGEBRAIC[AV_fCass_inf] = 0.6 / (1.0 + pow(STATES[Ca_ss] / 0.05, 2.0)) + 0.4;
    ALGEBRAIC[AV_tau_fCass] = 80.0 / (1.0 + pow(STATES[Ca_ss] / 0.05, 2.0)) + 2.0;
    RATES[fCass] = (ALGEBRAIC[AV_fCass_inf] - STATES[fCass]) / ALGEBRAIC[AV_tau_fCass];

    /* L_type_Ca_current_f_gate */
    ALGEBRAIC[AV_f_inf] = divOnePlusExp(1.0, (STATES[V] + 20.0) / 7.0);
    ALGEBRAIC[AV_tau_f] = 1102.5 * exp(-pow(STATES[V] + 27.0, 2.0) / 225.0) + divOnePlusExp(200.0, (13.0 - STATES[V]) / 10.0) + divOnePlusExp(180.0, (STATES[V] + 30.0) / 10.0) + 20.0;
    RATES[f] = (ALGEBRAIC[AV_f_inf] - STATES[f]) / ALGEBRAIC[AV_tau_f];

    /* calcium_pump_current */
    ALGEBRAIC[AV_i_p_Ca] = CONSTANTS[AC_g_pCa] * STATES[Ca_i] / (STATES[Ca_i] + CONSTANTS[AC_K_pCa]);

    /* fast_sodium_current_h_gate */
    ALGEBRAIC[AV_alpha_h] = ((STATES[V] < -40.0) ? 0.057 * exp(-(STATES[V] + 80.0) / 6.8) : 0.0);
    ALGEBRAIC[AV_beta_h] = ((STATES[V] < -40.0) ? 2.7 * exp(0.079 * STATES[V]) + 310000.0 * exp(0.3485 * STATES[V]) : 0.77 / (0.13 * (1.0 + exp((STATES[V] + 10.66) / -11.1))));
    ALGEBRAIC[AV_h_inf] = divPowOnePlusExp(1.0, (STATES[V] + 71.55) / 7.43, 2.0);
    ALGEBRAIC[AV_tau_h] = 1.0 / (ALGEBRAIC[AV_alpha_h] + ALGEBRAIC[AV_beta_h]);
    RATES[h] = (ALGEBRAIC[AV_h_inf] - STATES[h]) / ALGEBRAIC[AV_tau_h];

    /* fast_sodium_current_j_gate */
    ALGEBRAIC[AV_alpha_j] = ((STATES[V] < -40.0) ? divOnePlusExp((-25428.0 * exp(0.2444 * STATES[V]) - 6.948e-06 * exp(-0.04391 * STATES[V])) * (STATES[V] + 37.78), 0.311 * (STATES[V] + 79.23)) : 0.0);
    ALGEBRAIC[AV_beta_j] = ((STATES[V] < -40.0) ? divOnePlusExp(0.02424 * exp(-0.01052 * STATES[V]), -0.1378 * (STATES[V] + 40.14)) : divOnePlusExp(0.6 * exp(0.057 * STATES[V]), -0.1 * (STATES[V] + 32.0)));
    ALGEBRAIC[AV_j_inf] = divPowOnePlusExp(1.0, (STATES[V] + 71.55) / 7.43, 2.0);
    ALGEBRAIC[AV_tau_j] = 1.0 / (ALGEBRAIC[AV_alpha_j] + ALGEBRAIC[AV_beta_j]);
    RATES[j] = (ALGEBRAIC[AV_j_inf] - STATES[j]) / ALGEBRAIC[AV_tau_j];

    /* fast_sodium_current_m_gate */
    ALGEBRAIC[AV_alpha_m] = divOnePlusExp(1.0, (-60.0 - STATES[V]) / 5.0);
    ALGEBRAIC[AV_beta_m] = divOnePlusExp(0.1, (STATES[V] + 35.0) / 5.0) + divOnePlusExp(0.1, (STATES[V] - 50.0) / 200.0);
    ALGEBRAIC[AV_m_inf] = divPowOnePlusExp(1.0, (-56.86 - STATES[V]) / 9.03, 2.0);
    ALGEBRAIC[AV_tau_m] = ALGEBRAIC[AV_alpha_m] * ALGEBRAIC[AV_beta_m];
    RATES[m] = (ALGEBRAIC[AV_m_inf] - STATES[m]) / ALGEBRAIC[AV_tau_m];

    /* rapid_time_dependent_potassium_current_Xr1_gate */
    ALGEBRAIC[AV_alpha_xr1] = divOnePlusExp(450.0, (-45.0 - STATES[V]) / 10.0);
    ALGEBRAIC[AV_beta_xr1] = divOnePlusExp(6.0, (STATES[V] + 30.0) / 11.5);
    ALGEBRAIC[AV_xr1_inf] = divOnePlusExp(1.0, (-26.0 - STATES[V]) / 7.0);
    ALGEBRAIC[AV_tau_xr1] = ALGEBRAIC[AV_alpha_xr1] * ALGEBRAIC[AV_beta_xr1];
    RATES[Xr1] = (ALGEBRAIC[AV_xr1_inf] - STATES[Xr1]) / ALGEBRAIC[AV_tau_xr1];

    /* rapid_time_dependent_potassium_current_Xr2_gate */
    ALGEBRAIC[AV_alpha_xr2] = divOnePlusExp(3.0, (-60.0 - STATES[V]) / 20.0);
    ALGEBRAIC[AV_beta_xr2] = divOnePlusExp(1.12, (STATES[V] - 60.0) / 20.0);
    ALGEBRAIC[AV_xr2_inf] = divOnePlusExp(1.0, (STATES[V] + 88.0) / 24.0);
    ALGEBRAIC[AV_tau_xr2] = ALGEBRAIC[AV_alpha_xr2] * ALGEBRAIC[AV_beta_xr2];
    RATES[Xr2] = (ALGEBRAIC[AV_xr2_inf] - STATES[Xr2]) / ALGEBRAIC[AV_tau_xr2];

    /* slow_time_dependent_potassium_current_Xs_gate */
    ALGEBRAIC[AV_alpha_xs] = divSqrtOnePlusExp(1400.0, (5.0 - STATES[V]) / 6.0);
    ALGEBRAIC[AV_beta_xs] = divOnePlusExp(1.0, (STATES[V] - 35.0) / 15.0);
    ALGEBRAIC[AV_xs_inf] = divOnePlusExp(1.0, (-5.0 - STATES[V]) / 14.0);
    ALGEBRAIC[AV_tau_xs] = ALGEBRAIC[AV_alpha_xs] * ALGEBRAIC[AV_beta_xs] + 80.0;
    RATES[Xs] = (ALGEBRAIC[AV_xs_inf] - STATES[Xs]) / ALGEBRAIC[AV_tau_xs];

    /* transient_outward_current_r_gate */
    ALGEBRAIC[AV_r_inf] = divOnePlusExp(1.0, (20.0 - STATES[V]) / 6.0);
    ALGEBRAIC[AV_tau_r] = 9.5 * exp(-pow(STATES[V] + 40.0, 2.0) / 1800.0) + 0.8;
    RATES[r] = (ALGEBRAIC[AV_r_inf] - STATES[r]) / ALGEBRAIC[AV_tau_r];

    /* transient_outward_current_s_gate */
    ALGEBRAIC[AV_s_inf] = divOnePlusExp(1.0, (STATES[V] + CONSTANTS[AC_sInfShift]) / 5.0);
    ALGEBRAIC[AV_tau_s] = CONSTANTS[AC_tauSGaussAmp] * exp(-pow(STATES[V] + CONSTANTS[AC_tauSGaussShift], 2.0) / CONSTANTS[AC_tauSGaussWidth]) + divOnePlusExp(CONSTANTS[AC_tauSSigmoidAmp], (STATES[V] - 20.0) / 5.0) + CONSTANTS[AC_tauSOffset];
    RATES[s] = (ALGEBRAIC[AV_s_inf] - STATES[s]) / ALGEBRAIC[AV_tau_s];

    /* calcium_dynamics */
    const double cytosolicBufferCapacity = troponinBindingRate ? CONSTANTS[AC_Buf_c] - CONSTANTS[AC_Tn_c_max] : CONSTANTS[AC_Buf_c];
    ALGEBRAIC[AV_Ca_i_bufc] = 1.0 / (1.0 + cytosolicBufferCapacity * CONSTANTS[AC_K_buf_c] / pow(STATES[Ca_i] + CONSTANTS[AC_K_buf_c], 2.0));
    ALGEBRAIC[AV_Ca_sr_bufsr] = 1.0 / (1.0 + CONSTANTS[AC_Buf_sr] * CONSTANTS[AC_K_buf_sr] / pow(STATES[Ca_SR] + CONSTANTS[AC_K_buf_sr], 2.0));
    ALGEBRAIC[AV_Ca_ss_bufss] = 1.0 / (1.0 + CONSTANTS[AC_Buf_ss] * CONSTANTS[AC_K_buf_ss] / pow(STATES[Ca_ss] + CONSTANTS[AC_K_buf_ss], 2.0));
    ALGEBRAIC[AV_i_leak] = CONSTANTS[AC_V_leak] * (STATES[Ca_SR] - STATES[Ca_i]);
    ALGEBRAIC[AV_i_up] = CONSTANTS[AC_Vmax_up] / (1.0 + pow(CONSTANTS[AC_K_up], 2.0) / pow(STATES[Ca_i], 2.0));
    ALGEBRAIC[AV_i_xfer] = CONSTANTS[AC_V_xfer] * (STATES[Ca_ss] - STATES[Ca_i]);
    ALGEBRAIC[AV_kcasr] = CONSTANTS[AC_max_sr] - (CONSTANTS[AC_max_sr] - CONSTANTS[AC_min_sr]) / (1.0 + pow(CONSTANTS[AC_EC] / STATES[Ca_SR], 2.0));
    ALGEBRAIC[AV_k1] = CONSTANTS[AC_k1_prime] / ALGEBRAIC[AV_kcasr];
    ALGEBRAIC[AV_k2] = CONSTANTS[AC_k2_prime] * ALGEBRAIC[AV_kcasr];
    ALGEBRAIC[AV_O] = ALGEBRAIC[AV_k1] * pow(STATES[Ca_ss], 2.0) * STATES[R_prime] / (CONSTANTS[AC_k3] + ALGEBRAIC[AV_k1] * pow(STATES[Ca_ss], 2.0));
    RATES[R_prime] = -ALGEBRAIC[AV_k2] * STATES[Ca_ss] * STATES[R_prime] + CONSTANTS[AC_k4] * (1.0 - STATES[R_prime]);
    ALGEBRAIC[AV_i_rel] = CONSTANTS[AC_V_rel] * ALGEBRAIC[AV_O] * (STATES[Ca_SR] - STATES[Ca_ss]);
    RATES[Ca_SR] = ALGEBRAIC[AV_Ca_sr_bufsr] * (ALGEBRAIC[AV_i_up] - (ALGEBRAIC[AV_i_rel] + ALGEBRAIC[AV_i_leak]));

    /* reversal_potentials */
    ALGEBRAIC[AV_E_Ca] = 0.5 * CONSTANTS[AC_R] * CONSTANTS[AC_T] / CONSTANTS[AC_F] * log(CONSTANTS[AC_Ca_o] / STATES[Ca_i]);
    ALGEBRAIC[AV_E_K] = CONSTANTS[AC_R] * CONSTANTS[AC_T] / CONSTANTS[AC_F] * log(CONSTANTS[AC_K_o] / STATES[K_i]);

    /* sodium_potassium_pump_current */
    ALGEBRAIC[AV_i_NaK] = CONSTANTS[AC_P_NaK] * CONSTANTS[AC_K_o] / (CONSTANTS[AC_K_o] + CONSTANTS[AC_K_mk]) * STATES[Na_i] / (STATES[Na_i] + CONSTANTS[AC_K_mNa]) / (1.0 + 0.1245 * exp(-0.1 * STATES[V] * CONSTANTS[AC_F] / (CONSTANTS[AC_R] * CONSTANTS[AC_T])) + 0.0353 * exp(-STATES[V] * CONSTANTS[AC_F] / (CONSTANTS[AC_R] * CONSTANTS[AC_T])));

    /* transient_outward_current */
    ALGEBRAIC[AV_i_to] = CONSTANTS[AC_g_to] * STATES[r] * STATES[s] * (STATES[V] - ALGEBRAIC[AV_E_K]);

    /* currents, calcium and concentrations */
    ALGEBRAIC[AV_i_CaL] = CONSTANTS[AC_g_CaL] * STATES[d] * STATES[f] * STATES[f2] * STATES[fCass]
        * Foam::ghkDrivingForce
          (
              (STATES[V] - 15.0) * CONSTANTS[AC_F] / (CONSTANTS[AC_R] * CONSTANTS[AC_T]),
              (STATES[V] - 15.0) * CONSTANTS[AC_F] * CONSTANTS[AC_F] / (CONSTANTS[AC_R] * CONSTANTS[AC_T]),
              2.0, CONSTANTS[AC_F], 0.25 * STATES[Ca_ss], CONSTANTS[AC_Ca_o]
          );
    ALGEBRAIC[AV_i_b_Ca] = CONSTANTS[AC_g_bca] * (STATES[V] - ALGEBRAIC[AV_E_Ca]);
    ALGEBRAIC[AV_alpha_K1] = divOnePlusExp(0.1, 0.06 * (STATES[V] - ALGEBRAIC[AV_E_K] - 200.0));
    ALGEBRAIC[AV_beta_K1] = divOnePlusExp((3.0 * exp(0.0002 * (STATES[V] - ALGEBRAIC[AV_E_K] + 100.0)) + exp(0.1 * (STATES[V] - ALGEBRAIC[AV_E_K] - 10.0))), -0.5 * (STATES[V] - ALGEBRAIC[AV_E_K]));
    ALGEBRAIC[AV_i_p_K] = divOnePlusExp(CONSTANTS[AC_g_pK] * (STATES[V] - ALGEBRAIC[AV_E_K]), (25.0 - STATES[V]) / 5.98);
    ALGEBRAIC[AV_i_Kr] = CONSTANTS[AC_g_Kr] * sqrt(CONSTANTS[AC_K_o] / 5.4) * STATES[Xr1] * STATES[Xr2] * (STATES[V] - ALGEBRAIC[AV_E_K]);
    ALGEBRAIC[AV_E_Ks] = CONSTANTS[AC_R] * CONSTANTS[AC_T] / CONSTANTS[AC_F] * log((CONSTANTS[AC_K_o] + CONSTANTS[AC_P_kna] * CONSTANTS[AC_Na_o]) / (STATES[K_i] + CONSTANTS[AC_P_kna] * STATES[Na_i]));
    ALGEBRAIC[AV_E_Na] = CONSTANTS[AC_R] * CONSTANTS[AC_T] / CONSTANTS[AC_F] * log(CONSTANTS[AC_Na_o] / STATES[Na_i]);
    ALGEBRAIC[AV_i_NaCa] = CONSTANTS[AC_K_NaCa] * (exp(CONSTANTS[AC_gamma] * STATES[V] * CONSTANTS[AC_F] / (CONSTANTS[AC_R] * CONSTANTS[AC_T])) * pow(STATES[Na_i], 3.0) * CONSTANTS[AC_Ca_o] - exp((CONSTANTS[AC_gamma] - 1.0) * STATES[V] * CONSTANTS[AC_F] / (CONSTANTS[AC_R] * CONSTANTS[AC_T])) * pow(CONSTANTS[AC_Na_o], 3.0) * STATES[Ca_i] * CONSTANTS[AC_alpha]) / ((pow(CONSTANTS[AC_Km_Nai], 3.0) + pow(CONSTANTS[AC_Na_o], 3.0)) * (CONSTANTS[AC_Km_Ca] + CONSTANTS[AC_Ca_o]) * (1.0 + CONSTANTS[AC_K_sat] * exp((CONSTANTS[AC_gamma] - 1.0) * STATES[V] * CONSTANTS[AC_F] / (CONSTANTS[AC_R] * CONSTANTS[AC_T]))));
    const double cytosolicCalciumFlux = (ALGEBRAIC[AV_i_leak] - ALGEBRAIC[AV_i_up]) * CONSTANTS[AC_V_sr] / CONSTANTS[AC_V_c] + ALGEBRAIC[AV_i_xfer] - (ALGEBRAIC[AV_i_b_Ca] + ALGEBRAIC[AV_i_p_Ca] - 2.0 * ALGEBRAIC[AV_i_NaCa]) * CONSTANTS[AC_Cm] / (2.0 * CONSTANTS[AC_V_c] * CONSTANTS[AC_F]);
    RATES[Ca_i] = ALGEBRAIC[AV_Ca_i_bufc] * (troponinBindingRate ? cytosolicCalciumFlux - CONSTANTS[AC_Tn_c_max] * (*troponinBindingRate) : cytosolicCalciumFlux);
    RATES[Ca_ss] = ALGEBRAIC[AV_Ca_ss_bufss] * (-ALGEBRAIC[AV_i_CaL] * CONSTANTS[AC_Cm] / (2.0 * CONSTANTS[AC_V_ss] * CONSTANTS[AC_F]) + ALGEBRAIC[AV_i_rel] * CONSTANTS[AC_V_sr] / CONSTANTS[AC_V_ss] - ALGEBRAIC[AV_i_xfer] * CONSTANTS[AC_V_c] / CONSTANTS[AC_V_ss]);
    ALGEBRAIC[AV_i_Na] = CONSTANTS[AC_g_Na] * pow(STATES[m], 3.0) * STATES[h] * STATES[j] * (STATES[V] - ALGEBRAIC[AV_E_Na]);
    ALGEBRAIC[AV_xK1_inf] = ALGEBRAIC[AV_alpha_K1] / (ALGEBRAIC[AV_alpha_K1] + ALGEBRAIC[AV_beta_K1]);
    ALGEBRAIC[AV_i_Ks] = CONSTANTS[AC_g_Ks] * pow(STATES[Xs], 2.0) * (STATES[V] - ALGEBRAIC[AV_E_Ks]);
    ALGEBRAIC[AV_i_b_Na] = CONSTANTS[AC_g_bna] * (STATES[V] - ALGEBRAIC[AV_E_Na]);
    ALGEBRAIC[AV_i_K1] = CONSTANTS[AC_g_K1] * ALGEBRAIC[AV_xK1_inf] * sqrt(CONSTANTS[AC_K_o] / 5.4) * (STATES[V] - ALGEBRAIC[AV_E_K]);
    RATES[Na_i] = -(ALGEBRAIC[AV_i_Na] + ALGEBRAIC[AV_i_b_Na] + 3.0 * ALGEBRAIC[AV_i_NaK] + 3.0 * ALGEBRAIC[AV_i_NaCa]) / (CONSTANTS[AC_V_c] * CONSTANTS[AC_F]) * CONSTANTS[AC_Cm];
    ALGEBRAIC[Iion_cm] = ALGEBRAIC[AV_i_K1] + ALGEBRAIC[AV_i_to] + ALGEBRAIC[AV_i_Kr] + ALGEBRAIC[AV_i_Ks] + ALGEBRAIC[AV_i_CaL] + ALGEBRAIC[AV_i_NaK] + ALGEBRAIC[AV_i_Na] + ALGEBRAIC[AV_i_b_Na] + ALGEBRAIC[AV_i_NaCa] + ALGEBRAIC[AV_i_b_Ca] + ALGEBRAIC[AV_i_p_K] + ALGEBRAIC[AV_i_p_Ca];
    RATES[V] = 0.0;
    if (solveVmWithinODESolver)
    {
        RATES[V] = -ALGEBRAIC[Iion_cm] - ALGEBRAIC[Istim];
    }
    RATES[K_i] = -(ALGEBRAIC[AV_i_K1] + ALGEBRAIC[AV_i_to] + ALGEBRAIC[AV_i_Kr] + ALGEBRAIC[AV_i_Ks] + ALGEBRAIC[AV_i_p_K] + ALGEBRAIC[Istim] - 2.0 * ALGEBRAIC[AV_i_NaK]) / (CONSTANTS[AC_V_c] * CONSTANTS[AC_F]) * CONSTANTS[AC_Cm];
}
