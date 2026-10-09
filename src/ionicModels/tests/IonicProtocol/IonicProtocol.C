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

\*---------------------------------------------------------------------------*/

// Matched backend regression over two paced beats (spontaneous for Fabbri).
// This is a correctness run, not a throughput benchmark or a convergence proof.
#include "ionicModel.H"
#include "IStringStream.H"
#include <cuda_runtime.h>
#include <cmath>
#include <iostream>
#include <iomanip>
#include <sstream>
#include <stdexcept>

int main(int argc, char** argv)
{
    using namespace Foam;
    if (argc!=4) return 2;
    try
    {
        int count=0;
        if (cudaGetDeviceCount(&count)!=cudaSuccess || count<1)
            throw std::runtime_error("CUDA required");
        const word name(argv[1]), method(argv[2]);
        const scalar dt=std::stod(argv[3]);
        const bool native=name=="TNNP" || name=="BuenoOrovio" || name=="TWorld" || name=="ToRORd_dynCl";
        const word tissue=native ? word("epicardialCells") : word("myocyte");
        const scalar amplitude=name=="Fabbri" ? 0 : name=="AlievPanfilov" ? 0.4
            : name=="BuenoOrovio" ? 2 : 60;
        auto make=[&](const word& model, const word& backend)
        {
            std::ostringstream text;
            text<<"ionicModel "<<model<<"; tissue "<<tissue<<"; batchedIntegrator "<<method
                <<"; batchedBackend "<<backend<<"; batchedSubsteps 1; solver RKF45; absTol 1e-10; relTol 1e-8; "
                <<"singleCellStimulus { stim_start 20; stim_period_S1 500; stim_duration 1; "
                <<"stim_amplitude "<<amplitude<<"; nstim1 2; stim_period_S2 0; nstim2 0; }";
            IStringStream input(text.str());
            return ionicModel::New(dictionary(input),1,dt,true);
        };
        auto host=make(name+"compactBatched","host"), gpu=make(name+"compactBatched","cuda");
        scalarField vm(1,0), a(1), b(1);
        const label steps=label(std::llround((name=="Fabbri" ? 2.0 : 1.0)/dt));
        double maxCurrent=0,maxState=0,minimum=1e300,maximum=-1e300;
        std::cout<<std::setprecision(17);
        for (label step=0; step<steps; ++step)
        {
            const scalar t=step*dt;
            host->solveODE(t,dt,vm,a); gpu->solveODE(t,dt,vm,b);
            if (!std::isfinite(a[0]) || !std::isfinite(b[0]))
            {
                std::cerr<<"NONFINITE_CURRENT host="<<a[0]<<" cuda="<<b[0]<<'\n';
                throw std::runtime_error("nonfinite current at "+std::to_string(t));
            }
            maxCurrent=std::fmax(maxCurrent,std::abs(a[0]-b[0]));
            if (std::abs(a[0]-b[0]) > 1e-8+1e-8*std::abs(a[0]))
                throw std::runtime_error("long current parity at "+std::to_string(t));
            if (step%100==0 || step+1==steps)
            {
                const scalarField x=host->stateVariableValues(), y=gpu->stateVariableValues();
                forAll(x,i)
                {
                    if (!std::isfinite(x[i]) || !std::isfinite(y[i]))
                        throw std::runtime_error("nonfinite state at "+std::to_string(t));
                    maxState=std::fmax(maxState,std::abs(x[i]-y[i]));
                    if (std::abs(x[i]-y[i]) > 1e-8+1e-8*std::abs(x[i]))
                        throw std::runtime_error("long state parity at "+std::to_string(t));
                }
                const double voltage=host->signal(0,CouplingSignal::VM);
                minimum=std::fmin(minimum,voltage); maximum=std::fmax(maximum,voltage);
                if (step%1000==0) std::cout<<"TRACE,"<<t+dt<<','<<voltage<<','
                    <<gpu->signal(0,CouplingSignal::VM)<<','<<a[0]<<','<<b[0]<<'\n';
            }
        }
        std::cout<<"IONIC_PROTOCOL_PASS model="<<name<<" method="<<method<<" dt="<<dt
            <<" steps="<<steps<<" max_state="<<maxState<<" max_current="<<maxCurrent
            <<" min_vm_mV="<<minimum<<" max_vm_mV="<<maximum<<'\n';
    }
    catch (const std::exception& error)
    {
        std::cerr<<"IONIC_PROTOCOL_FAIL "<<error.what()<<'\n';
        return 1;
    }
}
