#pragma once
// Original scalar rate form, with an explicit study-only switch choice.
// Preserves independent scalar rates rather than copying effective RL pairs.
inline void
buenoStudyReference(double VOI, double* CONSTANTS, double* RATES, double* STATES, double* ALGEBRAIC, int tissueFlag, bool solveVmWithinODESolver, const Foam::StimulusProtocol& stimulus)
{
    const auto heaviside=[](double x) {
#if STUDY_SHARP
        return static_cast<double>(x>0.0);
#else
        return 0.5*(1.0+std::tanh(x/1e-4));
#endif
    };
        ALGEBRAIC[tauSo] = CONSTANTS[tauSo1]
                    + (CONSTANTS[tauSo2] - CONSTANTS[tauSo1])
                    * (1.0 + tanh(CONSTANTS[kSo] * (STATES[u] - CONSTANTS[uSo]))) / 2.0;

        ALGEBRAIC[tauO] = (1.0 - heaviside(STATES[u] - CONSTANTS[thetaO])) * CONSTANTS[tauO1]
                    + heaviside(STATES[u] - CONSTANTS[thetaO]) * CONSTANTS[tauO2];

        ALGEBRAIC[Jfi] = -STATES[v] * heaviside(STATES[u] - CONSTANTS[thetaV])
                    * (STATES[u] - CONSTANTS[thetaV]) * (CONSTANTS[uU] - STATES[u]) / CONSTANTS[tauFi];

        ALGEBRAIC[Jso] = (STATES[u] - CONSTANTS[uO]) * (1.0 - heaviside(STATES[u] - CONSTANTS[thetaW])) / ALGEBRAIC[tauO]
                    + heaviside(STATES[u] - CONSTANTS[thetaW]) / ALGEBRAIC[tauSo];

        ALGEBRAIC[Jsi] = -heaviside(STATES[u] - CONSTANTS[thetaW])
                    * STATES[w] * STATES[s] / CONSTANTS[tauSi];

        ALGEBRAIC[Jion] = ALGEBRAIC[Jfi] + ALGEBRAIC[Jso] + ALGEBRAIC[Jsi];

        ALGEBRAIC[tauVMinus] = (1.0 - heaviside(STATES[u] - CONSTANTS[thetaVMinus])) * CONSTANTS[tauV1Minus]
                        + heaviside(STATES[u] - CONSTANTS[thetaVMinus]) * CONSTANTS[tauV2Minus];

        ALGEBRAIC[tauWMinus] = CONSTANTS[tauW1Minus]
                        + (CONSTANTS[tauW2Minus] - CONSTANTS[tauW1Minus])
                        * (1.0 + tanh(CONSTANTS[kWMinus] * (STATES[u] - CONSTANTS[uWMinus]))) / 2.0;

        ALGEBRAIC[tauS] = (1.0 - heaviside(STATES[u] - CONSTANTS[thetaW])) * CONSTANTS[tauS1]
                    + heaviside(STATES[u] - CONSTANTS[thetaW]) * CONSTANTS[tauS2];

        ALGEBRAIC[vInfty] = heaviside(CONSTANTS[thetaVMinus]- STATES[u]);

        ALGEBRAIC[wInfty] = (1.0 - heaviside(STATES[u] - CONSTANTS[thetaO]))
                    * (1.0 - STATES[u] / CONSTANTS[tauWInfty])
                    + heaviside(STATES[u] - CONSTANTS[thetaO]) * CONSTANTS[wInftyStar];

        RATES[v] = (1.0 - heaviside(STATES[u] - CONSTANTS[thetaV]))
                * (ALGEBRAIC[vInfty] - STATES[v]) / ALGEBRAIC[tauVMinus]
                - heaviside(STATES[u] - CONSTANTS[thetaV]) * STATES[v] / CONSTANTS[tauVPlus];

        RATES[w] = (1.0 - heaviside(STATES[u] - CONSTANTS[thetaW]))
                * (ALGEBRAIC[wInfty] - STATES[w]) / ALGEBRAIC[tauWMinus]
                - heaviside(STATES[u] - CONSTANTS[thetaW]) * STATES[w] / CONSTANTS[tauWPlus];

        RATES[s] = ((1.0 + tanh(CONSTANTS[kS] * (STATES[u] - CONSTANTS[uS]))) / 2.0 - STATES[s]) / ALGEBRAIC[tauS];


        ALGEBRAIC[Istim] = computeIstim(VOI, stimulus);

        if (solveVmWithinODESolver)
            {
                RATES[u] = -ALGEBRAIC[Jion] - ALGEBRAIC[Istim];
            }
}
