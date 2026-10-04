/*---------------------------------------------------------------------------*\
License
    This file is part of cardiacFoam.

    cardiacFoam is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation, either version 3 of the License, or (at your
    option) any later version.

    cardiacFoam is distributed in the hope that it will be useful, but
    WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU
    General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with cardiacFoam. If not, see <http://www.gnu.org/licenses/>.
\*---------------------------------------------------------------------------*/

#include "activeTensionModel.H"
#include "electromechanicalSignalProvider.H"
#include <cmath>
#include <cstdio>

using namespace Foam;
class Signals : public ElectromechanicalSignalProvider
{
public:
    scalar time = 0;
    bool hasSignal(const CouplingSignal signal) const override { return signal == CouplingSignal::CAI; }
    scalar signal(const label i, const CouplingSignal) const override
    {
        const scalar t = time - 0.002 - i*1e-5;
        return 0.0001 + (t > 0 ? 0.001*(1-std::exp(-t/0.003))*std::exp(-t/0.05) : 0);
    }
};
int main()
{
    const label cells = 64;
    dictionary scalarDict;
    scalarDict.add("activeTensionModel", word("LandNiederer"));
    dictionary ode;
    ode.add("solver", word("RKF45"));
    ode.add("absTol", scalar(1e-8));
    ode.add("relTol", scalar(1e-6));
    scalarDict.add("ODESolver", ode);
    autoPtr<activeTensionModel> scalarModel = activeTensionModel::New(scalarDict, cells);
    autoPtr<activeTensionModel> scalarReference = activeTensionModel::New(scalarDict, cells);
    Signals scalarInput;
    scalarModel->setElectromechanicalSignalProvider(scalarInput);
    scalarReference->setElectromechanicalSignalProvider(scalarInput);
    scalarField resting(cells, 0.0001);
    scalarModel->preconditionToRestingState(resting);
    scalarReference->preconditionToRestingState(resting);
    for (label step = 1; step <= 2; ++step)
    {
        scalarInput.time = step*1e-5;
        scalarModel->checkpointCouplingState();
        scalarField trialLambda(cells, 1.01), trialTa(cells);
        for (label trial = 0; trial < 3; ++trial)
        {
            scalarModel->calculateTension(scalarInput.time, 1e-5, trialLambda, trialTa);
            scalarModel->restoreCouplingState();
        }
        scalarField lambda(cells, 1 - step*1e-5), actual(cells), expected(cells);
        scalarModel->calculateTension(scalarInput.time, 1e-5, lambda, actual);
        scalarReference->calculateTension(scalarInput.time, 1e-5, lambda, expected);
        const auto* states = scalarModel->states();
        const auto* referenceStates = scalarReference->states();
        scalar stateError = 0;
        forAll(*states, i)
        {
            stateError = max(stateError, max(mag((*states)[i]-(*referenceStates)[i])));
        }
        if (max(mag(actual-expected)) > 1e-12 || stateError > 1e-13)
        {
            std::printf("SCALAR_ROLLBACK_FAIL step=%d\n", step);
            return 1;
        }
    }
    std::printf("SCALAR_ROLLBACK_PASS\n");
    for (const label substeps : {1, 10})
    {
        dictionary hostDict;
        hostDict.add("activeTensionModel", word("LandNiedererBatched"));
        hostDict.add("batchedUseCUDA", false);
        hostDict.add("batchedSubsteps", substeps);
        dictionary cudaDict(hostDict);
        cudaDict.set("batchedUseCUDA", true);
        autoPtr<activeTensionModel> host = activeTensionModel::New(hostDict, cells);
        autoPtr<activeTensionModel> gpu = activeTensionModel::New(cudaDict, cells);
        autoPtr<activeTensionModel> reference = activeTensionModel::New(hostDict, cells);
        Signals input;
        host->setElectromechanicalSignalProvider(input);
        gpu->setElectromechanicalSignalProvider(input);
        reference->setElectromechanicalSignalProvider(input);
        scalarField resting(cells, 0.0001);
        host->preconditionToRestingState(resting);
        gpu->preconditionToRestingState(resting);
        reference->preconditionToRestingState(resting);
        scalarField lambda(cells, 1.0), hostTa(cells), gpuTa(cells);
        scalar maxTa = 0, maxState = 0, maxRate = 0;
        for (label step = 1; step <= 3000; ++step)
        {
            input.time = step*1e-5;
            forAll(lambda, i)
            {
                // Smooth shortening plus bounded rate reversals exercise the cap.
                lambda[i] = 1 - 0.04*(1-std::exp(-input.time/0.02));
                if (i % 2) lambda[i] += (step % 2 ? 0.0002 : -0.0002);
            }
            if (step <= 2)
            {
                host->checkpointCouplingState();
                gpu->checkpointCouplingState();
                scalarField trialLambda(cells, 1.01), trialTa(cells);
                for (label trial = 0; trial < 3; ++trial)
                {
                    host->calculateTension(input.time, 1e-5, trialLambda, trialTa);
                    gpu->calculateTension(input.time, 1e-5, trialLambda, trialTa);
                    host->restoreCouplingState();
                    gpu->restoreCouplingState();
                }
            }
            host->calculateTension(input.time, 1e-5, lambda, hostTa);
            gpu->calculateTension(input.time, 1e-5, lambda, gpuTa);
            if (step <= 2)
            {
                scalarField referenceTa(cells);
                reference->calculateTension(input.time, 1e-5, lambda, referenceTa);
                if (max(mag(hostTa-referenceTa)) > 1e-12 || max(mag(gpuTa-referenceTa)) > 1e-12)
                {
                    std::printf("ROLLBACK_FAIL step=%d\n", step);
                    return 1;
                }
            }
            maxTa = max(maxTa, max(mag(hostTa-gpuTa)));
            const auto* hs = host->states();
            const auto* gs = gpu->states();
            forAll(*hs, i)
            {
                maxState = max(maxState, max(mag((*hs)[i]-(*gs)[i])));
                maxRate = max(maxRate, max(mag(host->rateVariableValues(i)-gpu->rateVariableValues(i))));
            }
        }
        std::printf("REPLAY substeps=%d Ta_kPa=%.17g states=%.17g rates=%.17g\n", substeps, maxTa, maxState, maxRate);
        if (maxTa > 1e-12 || maxState > 1e-13 || maxRate > 1e-13) return 1;
    }
}
