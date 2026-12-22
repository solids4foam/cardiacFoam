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
    Equations of the RDQ20-MF active-tension model, human body-temperature
    parameters.

Reference
    Regazzoni F, Dede L, Quarteroni A (2020).
    Biophysically detailed mathematical models of multiscale cardiac active
    mechanics.
    PLOS Computational Biology 16(10):e1008294.
    DOI: 10.1371/journal.pcbi.1008294

Author
    Simao Nieto de Castro, UCD.
\*---------------------------------------------------------------------------*/

#ifndef RDQ20MF_2020_H
#define RDQ20MF_2020_H

#include <cmath>

#include "RDQ20MF_2020Names.H"

static const char* RDQ20MFSTATES_NAMES[NUM_STATES] =
{
    "RU_0000",
    "RU_0001",
    "RU_0010",
    "RU_0011",
    "RU_0100",
    "RU_0101",
    "RU_0110",
    "RU_0111",
    "RU_1000",
    "RU_1001",
    "RU_1010",
    "RU_1011",
    "RU_1100",
    "RU_1101",
    "RU_1110",
    "RU_1111",
    "XB_mu0P",
    "XB_mu1P",
    "XB_mu0N",
    "XB_mu1N"
};

static const char* RDQ20MFALGEBRAIC_NAMES[NUM_ALGEBRAIC] =
{
    "AV_permissivity",
    "AV_boundTroponin",
    "AV_boundTroponin_rate",
    "AV_Kd",
    "AV_overlap",
    "AV_Ta",
    "AV_stiffness",
    "AV_Cai",
    "AV_lambda",
    "AV_lambda_rate"
};

static const char* RDQ20MFCONSTANTS_NAMES[NUM_CONSTANTS] =
{
    "AC_LA",
    "AC_LM",
    "AC_LB",
    "AC_SL0",
    "AC_mu",
    "AC_gamma",
    "AC_Q",
    "AC_Kd0",
    "AC_alphaKd",
    "AC_Koff",
    "AC_Kbasic",
    "AC_mu0_fP",
    "AC_mu1_fP",
    "AC_r0",
    "AC_alpha",
    "AC_a_XB"
};

inline void RDQ20MFinitConsts(double* CONSTANTS, double* STATES)
{
    CONSTANTS[AC_LA] = 1.25; // um
    CONSTANTS[AC_LM] = 1.65; // um
    CONSTANTS[AC_LB] = 0.18; // um
    CONSTANTS[AC_SL0] = 2.2; // um
    CONSTANTS[AC_mu] = 10; // -
    CONSTANTS[AC_gamma] = 12; // -
    CONSTANTS[AC_Q] = 2; // -
    CONSTANTS[AC_Kd0] = 0.381; // uM
    CONSTANTS[AC_alphaKd] = -0.571; // uM/um
    CONSTANTS[AC_Koff] = 100; // 1/s
    CONSTANTS[AC_Kbasic] = 13; // 1/s
    CONSTANTS[AC_mu0_fP] = 32.653; // 1/s
    CONSTANTS[AC_mu1_fP] = 0.778; // 1/s
    CONSTANTS[AC_r0] = 134.31; // 1/s
    CONSTANTS[AC_alpha] = 25.184; // -
    CONSTANTS[AC_a_XB] = 22.894e3; // kPa

    for (int i = 0; i < NUM_STATES; ++i)
    {
        STATES[i] = 0.0;
    }
    STATES[RU_0000] = 1.0;
}


//- Dissociation constant of calcium from troponin [uM]
inline double RDQ20MFdissociation(const double* CONSTANTS, const double lambda)
{
    return CONSTANTS[AC_Kd0]
      - CONSTANTS[AC_alphaKd]*(2.15 - CONSTANTS[AC_SL0]*lambda);
}


//- Fraction of the thick filament in single overlap
inline double RDQ20MFoverlap(const double* CONSTANTS, const double SL)
{
    const double LA = CONSTANTS[AC_LA];
    const double LM = CONSTANTS[AC_LM];
    const double LB = CONSTANTS[AC_LB];
    const double LMh = 0.5*(LM - LB);

    if (SL > LA && SL <= LM)
    {
        return (SL - LA)/LMh;
    }
    if (SL > LM && SL <= 2*LA - LB)
    {
        return 0.5*(SL + LM - 2*LA)/LMh;
    }
    if (SL > 2*LA - LB && SL <= 2*LA + LB)
    {
        return 1.0;
    }
    if (SL > 2*LA + LB && SL <= 2*LA + LM)
    {
        return 0.5*(LM + 2*LA - SL)/LMh;
    }
    return 0.0;
}


//- Rates [1/s] and outputs for Cai [uM], fibre stretch and its rate [1/s]
inline void RDQ20MFevaluate
(
    const double* CONSTANTS,
    const double* STATES,
    double* RATES,
    double* ALGEBRAIC,
    const double Cai,
    const double lambda,
    const double lambdaRate
)
{
    // Probability below which the published code sets a conditional rate to 0
    const double minProbability = 1e-12;

    // Index of the regulatory unit state (left, centre, right, troponin)
    const auto ru = [](const int l, const int c, const int r, const int b)
    {
        return 8*l + 4*c + 2*r + b;
    };

    const double Kd = RDQ20MFdissociation(CONSTANTS, lambda);
    const double overlap = RDQ20MFoverlap(CONSTANTS, CONSTANTS[AC_SL0]*lambda);
    const double gamma = CONSTANTS[AC_gamma];
    const double gammaPow[3] = {1.0, gamma, gamma*gamma};

    // Flux out of each state by a transition of the centre tropomyosin (T)
    // and of the troponin (C)
    double fluxT[16];
    double fluxC[16];
    double permissivity = 0;
    double bound = 0;
    double boundRate = 0;
    double fluxPN = 0;
    double fluxNP = 0;
    for (int l = 0; l < 2; ++l)
    {
        for (int r = 0; r < 2; ++r)
        {
            for (int b = 0; b < 2; ++b)
            {
                const int n = ru(l, 0, r, b);
                const int p = ru(l, 1, r, b);

                fluxT[n] = STATES[n]*CONSTANTS[AC_Q]*CONSTANTS[AC_Kbasic]
                   *gammaPow[l + r]/(b ? 1.0 : CONSTANTS[AC_mu]);
                fluxT[p] =
                    STATES[p]*CONSTANTS[AC_Kbasic]*gammaPow[2 - l - r];

                const double Koff = CONSTANTS[AC_Koff];
                fluxC[n] = STATES[n]*(b ? Koff : Koff/Kd*Cai);
                fluxC[p] =
                    STATES[p]*(b ? Koff/CONSTANTS[AC_mu] : Koff/Kd*Cai);

                permissivity += STATES[p];
                fluxNP += fluxT[n];
                fluxPN += fluxT[p];
                bound += b ? STATES[n] + STATES[p] : 0.0;
                boundRate += (b ? -1.0 : 1.0)*(fluxC[n] + fluxC[p]);
            }
        }
    }

    // Mean-field rates of the outer units, given their own state a and that
    // of the centre unit c
    double rateL[2][2];
    double rateR[2][2];
    for (int a = 0; a < 2; ++a)
    {
        for (int c = 0; c < 2; ++c)
        {
            double fluxL = 0;
            double probL = 0;
            double fluxR = 0;
            double probR = 0;
            for (int o = 0; o < 2; ++o)
            {
                for (int b = 0; b < 2; ++b)
                {
                    fluxL += fluxT[ru(c, a, o, b)];
                    probL += STATES[ru(c, a, o, b)];
                    fluxR += fluxT[ru(o, a, c, b)];
                    probR += STATES[ru(o, a, c, b)];
                }
            }
            rateL[a][c] = probL > minProbability ? fluxL/probL : 0.0;
            rateR[a][c] = probR > minProbability ? fluxR/probR : 0.0;
        }
    }

    for (int l = 0; l < 2; ++l)
    {
        for (int c = 0; c < 2; ++c)
        {
            for (int r = 0; r < 2; ++r)
            {
                for (int b = 0; b < 2; ++b)
                {
                    const int i = ru(l, c, r, b);
                    const int iL = ru(1 - l, c, r, b);
                    const int iR = ru(l, c, 1 - r, b);

                    RATES[i] =
                        STATES[iL]*rateL[1 - l][c] - STATES[i]*rateL[l][c]
                      + STATES[iR]*rateR[1 - r][c] - STATES[i]*rateR[r][c]
                      + fluxT[ru(l, 1 - c, r, b)] - fluxT[i]
                      + fluxC[ru(l, c, r, 1 - b)] - fluxC[i];
                }
            }
        }
    }

    const double kPN =
        permissivity >= minProbability ? fluxPN/permissivity : 0.0;
    const double kNP =
        1 - permissivity >= minProbability ? fluxNP/(1 - permissivity) : 0.0;

    // Shortening velocity
    const double v = -lambdaRate;
    const double r = CONSTANTS[AC_r0] + CONSTANTS[AC_alpha]*std::fabs(v);

    const double mu0P = STATES[XB_mu0P];
    const double mu1P = STATES[XB_mu1P];
    const double mu0N = STATES[XB_mu0N];
    const double mu1N = STATES[XB_mu1N];

    RATES[XB_mu0P] =
        permissivity*CONSTANTS[AC_mu0_fP] - (r + kPN)*mu0P + kNP*mu0N;
    RATES[XB_mu1P] =
        permissivity*CONSTANTS[AC_mu1_fP] - v*mu0P - (r + kPN)*mu1P
      + kNP*mu1N;
    RATES[XB_mu0N] = kPN*mu0P - (r + kNP)*mu0N;
    RATES[XB_mu1N] = kPN*mu1P - v*mu0N - (r + kNP)*mu1N;

    ALGEBRAIC[AV_permissivity] = permissivity;
    ALGEBRAIC[AV_boundTroponin] = bound;
    ALGEBRAIC[AV_boundTroponin_rate] = boundRate;
    ALGEBRAIC[AV_Kd] = Kd;
    ALGEBRAIC[AV_overlap] = overlap;
    ALGEBRAIC[AV_Ta] = CONSTANTS[AC_a_XB]*(mu1P + mu1N)*overlap;
    ALGEBRAIC[AV_stiffness] = CONSTANTS[AC_a_XB]*(mu0P + mu0N)*overlap;
    ALGEBRAIC[AV_Cai] = Cai;
    ALGEBRAIC[AV_lambda] = lambda;
    ALGEBRAIC[AV_lambda_rate] = lambdaRate;
}

#endif

// ************************************************************************* //
