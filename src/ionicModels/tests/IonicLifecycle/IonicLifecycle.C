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

// Exercise real runtime model APIs, including resident-state replacement and
// checkpoint restore. Buffer roundtrips alone cannot validate these contracts.
#include "fvCFD.H"
#include "ionicModel.H"
#include <cuda_runtime.h>
#include <cmath>
#include <cstdlib>
#include <sstream>
#include <stdexcept>

using namespace Foam;

namespace
{
dictionary properties(const word& model, const word& tissue, const word& method,
    const word& backend="auto", const word& sex="neutral")
{
    std::ostringstream text;
    text << "ionicModel " << model << "; dimension \"2D\"; tissue " << tissue
         << "; sex " << sex
         << "; batchedIntegrator " << method
         << "; batchedBackend " << backend << "; batchedSubsteps 2; solver RKF45; absTol 1e-10; relTol 1e-8;";
    IStringStream input(text.str());
    return dictionary(input);
}

List<scalarField> states(const ionicModel& model, label cells)
{
    List<scalarField> result(cells);
    forAll(result, cell) result[cell] = model.stateVariableValues(cell);
    return result;
}

void compare(const scalarField& a, const scalarField& b, const char* stage)
{
    if (a.size() != b.size()) throw std::runtime_error("shape mismatch");
    forAll(a, i)
    {
        if (!std::isfinite(a[i]) || !std::isfinite(b[i])
         || mag(a[i]-b[i]) > 1e-10 + 1e-12*mag(a[i]))
        {
            std::ostringstream message;
            message << stage << " index=" << i << " host=" << a[i]
                    << " cuda=" << b[i] << " error=" << mag(a[i]-b[i]);
            throw std::runtime_error(message.str());
        }
    }
}

void compareStates(const ionicModel& a, const ionicModel& b, label cells, const char* stage)
{
    for (label cell=0; cell<cells; ++cell)
        compare(a.stateVariableValues(cell), b.stateVariableValues(cell), stage);
}

void advance(ionicModel& host, ionicModel& gpu, label cells, scalar t, bool predictor=false)
{
    scalarField vm(cells,-0.08), imHost(cells), imGpu(cells), rate(cells,1.0);
    if (predictor) { host.setVmRate(rate); gpu.setVmRate(rate); }
    host.solveODE(t,4e-7,vm,imHost);
    gpu.solveODE(t,4e-7,vm,imGpu);
    if (host.hasVmRate() || gpu.hasVmRate())
        throw std::runtime_error("voltage predictor retained after solve");
    host.clearVmRate(); gpu.clearVmRate();
    compare(imHost,imGpu,"current after advance");
    compareStates(host,gpu,cells,"states after advance");
    host.evaluateIonicCurrent(t+4e-7,vm,imHost);
    gpu.evaluateIonicCurrent(t+4e-7,vm,imGpu);
    compare(imHost,imGpu,"solved-voltage current refresh");
}
}

int main(int argc, char** argv)
{
    argList args(argc,argv);
    #include "createTime.H"
    #include "createMesh.H"
    try
    {
        int devices=0;
        if (cudaGetDeviceCount(&devices)!=cudaSuccess || devices<1)
            throw std::runtime_error("CUDA device required; fallback is not validation");
        const wordList models({"AlievPanfilov","BuenoOrovio","Courtemanche","Fabbri",
            "Gaur","Grandi","PerisYague","Stewart","TNNP","TWorld","ToRORd_dynCl","Trovato",
            "monodomainFDAManufacturedBatched"});
        volScalarField vmField(IOobject("Vm",runTime.timeName(),mesh,IOobject::NO_READ,
            IOobject::NO_WRITE),mesh,dimensionedScalar("Vm",dimless,-0.08));
        label checks=0;
        for (const word& model:models)
        {
            if (const char* only=std::getenv("IONIC_LIFECYCLE_MODEL"))
                if (model != only) continue;
            const bool nativeTissues = model=="BuenoOrovio" || model=="TNNP"
                || model=="TWorld" || model=="ToRORd_dynCl";
            const word runtimeModel=model=="monodomainFDAManufacturedBatched"
                ? model : word(model+"compactBatched");
            const wordList tissues=nativeTissues
                ? wordList({"epicardialCells","mCells","endocardialCells"})
                : wordList({"myocyte"});
            const wordList sexes=model=="TWorld"
                ? wordList({"neutral","male","female"}) : wordList({"neutral"});
            for (const word& tissue:tissues)
            for (const word& sex:sexes)
            for (const word& method:wordList({"euler","rushLarsen"}))
            for (bool solveVm:{false,true})
            for (label cells:{label(0),label(1),mesh.nCells()})
            {
                if (!cells && std::getenv("IONIC_LIFECYCLE_SKIP_EMPTY")) continue;
                Info<< "LIFECYCLE_CASE " << model << ' ' << method << " solveVm="
                    << solveVm << " cells=" << cells << " tissue=" << tissue
                    << " sex=" << sex << endl;
                auto host=ionicModel::New(properties(runtimeModel,tissue,method,"host",sex),cells,4e-7,solveVm);
                auto gpu=ionicModel::New(properties(runtimeModel,tissue,method,"cuda",sex),cells,4e-7,solveVm);
                if (!cells) { advance(host(),gpu(),cells,0); ++checks; continue; }

                for (label i=0;i<3;++i) advance(host(),gpu(),cells,i*4e-7,i==2 && !solveVm);
                List<scalarField> replacement=states(host(),cells);
                forAll(replacement,cell) replacement[cell][1]=replacement[cell][1]*1.01+1e-8;
                // Leave a pending device-owned state before the host mutation.
                scalarField vm(cells,-0.08),im(cells);
                gpu->solveODE(1.2e-6,4e-7,vm,im);
                if (!host->setStates(replacement) || !gpu->setStates(replacement))
                    throw std::runtime_error("setStates rejected valid shape");
                (void)gpu->signal(0,CouplingSignal::VM);
                compareStates(host(),gpu(),cells,"replacement after pending readback");
                advance(host(),gpu(),cells,1.6e-6);
                const auto before=states(gpu(),cells);
                List<scalarField> malformed(cells,scalarField(1,0));
                if (gpu->setStates(malformed)) throw std::runtime_error("accepted malformed states");
                forAll(before,cell) compare(before[cell],gpu->stateVariableValues(cell),"rejected mutation");

                if (cells==mesh.nCells())
                {
                    const auto saved=states(gpu(),cells);
                    gpu->writeRestartState(mesh);
                    advance(host(),gpu(),cells,2e-6);
                    if (!gpu->readRestartState(mesh) || !host->setStates(saved))
                        throw std::runtime_error("checkpoint restore failed");
                    compareStates(host(),gpu(),cells,"restored checkpoint");
                    host->refreshRestartState(runTime.value(),vmField.primitiveField());
                    gpu->refreshRestartState(runTime.value(),vmField.primitiveField());
                    advance(host(),gpu(),cells,2.4e-6,!solveVm);

                    // Import one state while device state is pending. Every
                    // unimported row must retain the completed ionic advance.
                    const word importedName=host->stateVariableNames()[1];
                    PtrList<volScalarField> fields(1);
                    fields.set(0,new volScalarField(IOobject(importedName,
                        runTime.timeName(),mesh,IOobject::NO_READ,IOobject::NO_WRITE,false),
                        mesh,dimensionedScalar("value",dimless,0)));
                    forAll(fields[0],cell)
                        fields[0].primitiveFieldRef()[cell]=saved[cell][1]*1.01+1e-8;
                    host->solveODE(2.8e-6,4e-7,vm,im);
                    gpu->solveODE(2.8e-6,4e-7,vm,im);
                    host->importFields(vmField,wordList(1,importedName),fields);
                    gpu->importFields(vmField,wordList(1,importedName),fields);
                    compareStates(host(),gpu(),cells,"partial field import");
                    advance(host(),gpu(),cells,3.2e-6,!solveVm);
                }
                if (nativeTissues && cells==mesh.nCells())
                {
                    IStringStream input("mode namedRegions; transitionMode blend; transitionWidth 0.1; "
                        "smoothing smoothstep; regions { a {range (0 0.5); baseline endocardialCells;} "
                        "b {range (0.5 1); baseline epicardialCells;} }");
                    dictionary heterogeneity(input);
                    scalarField positions(cells);
                    forAll(positions,i) positions[i]=scalar(i)/scalar(cells-1);
                    // Reconfiguration after device use may replace initial states.
                    host->configureIonicHeterogeneity(positions,heterogeneity);
                    gpu->configureIonicHeterogeneity(positions,heterogeneity);
                    compareStates(host(),gpu(),cells,"heterogeneous state reconfiguration");
                    advance(host(),gpu(),cells,2.8e-6,!solveVm);
                }
                if (model=="TWorld" || model=="ToRORd_dynCl")
                {
                    // Real model dispatch at zero/near-zero voltage, compared
                    // with the original scalar evaluator and its finite rates.
                    auto scalarModel=ionicModel::New(properties(model,tissue,method,"auto",sex),1,4e-7,true);
                    for (scalar voltage:{-1e-9,0.0,1e-9})
                    {
                        auto initial=states(host(),cells);
                        forAll(initial,cell) initial[cell][0]=voltage;
                        host->setStates(initial); gpu->setStates(initial);
                        scalarField rates(scalarModel->nEqns());
                        scalarModel->derivatives(0,initial[0],rates);
                        for (scalar value:rates)
                            if (!std::isfinite(value)) throw std::runtime_error("nonfinite scalar zero-voltage rate");
                        scalarField zeros(cells,voltage/1000),a(cells),b(cells);
                        host->solveODE(0,0,zeros,a); gpu->solveODE(0,0,zeros,b);
                        compare(a,b,"zero-voltage current");
                        compareStates(host(),gpu(),cells,"zero-voltage state");
                    }
                }
                ++checks;
            }
        }
        Info<< "IONIC_LIFECYCLE_PASS cases=" << checks << endl;
    }
    catch (const std::exception& error)
    {
        Info<< "IONIC_LIFECYCLE_FAIL " << error.what() << endl;
        return 1;
    }
    return 0;
}
