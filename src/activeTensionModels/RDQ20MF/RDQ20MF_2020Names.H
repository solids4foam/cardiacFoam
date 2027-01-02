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
    Index definitions for the RDQ20-MF model (mean-field, 20 states).

    RU_abcB is the probability that the left, centre and right regulatory
    units are in tropomyosin states a, b, c (0 non-permissive, 1 permissive)
    and the centre troponin in state B (0 unbound, 1 bound).
    XB_mu<p>P and XB_mu<p>N are the crossbridge moments of order p of
    permissive and non-permissive units.

    Units: s, uM, um, kPa.

Reference
    Regazzoni F, Dede L, Quarteroni A (2020).
    Biophysically detailed mathematical models of multiscale cardiac active
    mechanics.
    PLOS Computational Biology 16(10):e1008294.
    DOI: 10.1371/journal.pcbi.1008294

Author
    Simao Nieto de Castro, UCD.
\*---------------------------------------------------------------------------*/

#ifndef RDQ20MF_2020Names_H
#define RDQ20MF_2020Names_H

enum STATES_INDEX
{
    RU_0000 = 0,
    RU_0001,
    RU_0010,
    RU_0011,
    RU_0100,
    RU_0101,
    RU_0110,
    RU_0111,
    RU_1000,
    RU_1001,
    RU_1010,
    RU_1011,
    RU_1100,
    RU_1101,
    RU_1110,
    RU_1111,
    XB_mu0P,
    XB_mu1P,
    XB_mu0N,
    XB_mu1N,
    NUM_STATES
};

enum ALGEBRAIC_INDEX
{
    AV_permissivity = 0,
    AV_boundTroponin,
    AV_boundTroponin_rate,
    AV_Kd,
    AV_overlap,
    AV_Ta,
    AV_stiffness,
    AV_Cai,
    AV_lambda,
    AV_lambda_rate,
    NUM_ALGEBRAIC
};

enum CONSTANTS_INDEX
{
    AC_LA = 0,
    AC_LM,
    AC_LB,
    AC_SL0,
    AC_mu,
    AC_gamma,
    AC_Q,
    AC_Kd0,
    AC_alphaKd,
    AC_Koff,
    AC_Kbasic,
    AC_mu0_fP,
    AC_mu1_fP,
    AC_r0,
    AC_alpha,
    AC_a_XB,
    NUM_CONSTANTS
};

#endif

// ************************************************************************* //
