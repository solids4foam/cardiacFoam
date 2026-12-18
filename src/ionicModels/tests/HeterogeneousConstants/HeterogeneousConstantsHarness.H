#ifndef HeterogeneousConstantsHarness_H
#define HeterogeneousConstantsHarness_H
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

#include "fvCFD.H"
#include "ionicModel.H"
#include "batchedIonicCoreCUDA.H"
#include <cmath>
#include <cstring>
#include <stdexcept>

using namespace Foam;

inline void require(bool condition, const char* message)
{
    if (!condition) throw std::runtime_error(message);
}

template<class Model>
class Inspectable : public Model
{
public:
    using Model::Model;
    scalarField& row(label cell) { return this->constants(cell); }
    bool flush() { return this->uploadHeterogeneousConstants(this->cuda_); }
    void checkDeviceTable()
    {
        scalarField actual(this->nCells()*this->metadata_.nConstants);
        CARDIAC_CUDA_CHECK(cudaMemcpy(actual.data(), this->cuda_.d_cellConstants,
            sizeof(scalar)*actual.size(), cudaMemcpyDeviceToHost));
        for (label cell=0; cell<this->nCells(); ++cell)
            require(std::memcmp(actual.cdata()+cell*this->metadata_.nConstants,
                row(cell).cdata(), sizeof(scalar)*row(cell).size())==0,
                "resident constants differ from mutable host row");
    }
    void reallocate()
    {
        this->cuda_.free();
        this->cuda_.allocate(this->nCells(), this->nEqns(),
            this->nHotPathSupport(), this->metadata_.nConstants);
    }
};

template<class Model>
void check(const word& name, label cells, const word& method, bool solveVm, const word& sex="neutral")
{
    auto properties=[&](const word& backend)
    {
        IStringStream input("ionicModel "+name+"; tissue epicardialCells; dimension 2D; "
            "sex "+sex+"; batchedIntegrator "+method+"; batchedSubsteps 2; batchedBackend "+backend+";");
        return dictionary(input);
    };
    auto host = ionicModel::New(properties("host"),cells,4e-7,solveVm);
    auto gpu = ionicModel::New(properties("cuda"),cells,4e-7,solveVm);
    // Inspect the shared cache through the internal base class; the registered
    // compact wrappers are final and are exercised through runtime dispatch.
    Inspectable<Model> cache(properties("cuda"),cells,4e-7,solveVm);
    cache.reallocate();
    scalarField positions(cells),vm(cells,-.08),a(cells),b(cells);
    forAll(positions,i) positions[i]=scalar(i)/scalar(cells-1);
    IStringStream input("mode namedRegions; transitionMode blend; transitionWidth 0.1; "
        "smoothing smoothstep; regions { a { range (0 0.3); baseline endocardialCells; } "
        "b { range (0.3 0.7); baseline mCells; } c { range (0.7 1); baseline epicardialCells; } }");
    dictionary heterogeneity(input);
    auto configure=[&]() {
        host->configureIonicHeterogeneity(positions,heterogeneity);
        gpu->configureIonicHeterogeneity(positions,heterogeneity);
        cache.configureIonicHeterogeneity(positions,heterogeneity);
    };
    auto advance=[&](scalar t) {
        scalarField rate(cells,1);
        if (!solveVm) { host->setVmRate(rate); gpu->setVmRate(rate); }
        host->solveODE(t,4e-7,vm,a); gpu->solveODE(t,4e-7,vm,b);
        forAll(a,i)
        {
            if (!std::isfinite(a[i]) || !std::isfinite(b[i])
             || mag(a[i]-b[i])>1e-10+1e-12*mag(a[i]))
            {
                std::cerr << name << " method=" << method << " solveVm=" << solveVm
                    << " cells=" << cells << " t=" << t << " cell=" << i
                    << " host=" << a[i] << " cuda=" << b[i] << std::endl;
                throw std::runtime_error("heterogeneous current parity");
            }
        }
        for (label cell=0;cell<cells;++cell)
        {
            scalarField x=host->stateVariableValues(cell), y=gpu->stateVariableValues(cell);
            forAll(x,j) require(std::isfinite(x[j]) && std::isfinite(y[j])
                && mag(x[j]-y[j])<=1e-10+1e-12*mag(x[j]), "heterogeneous state parity");
        }
        require(!cache.flush(),"unchanged constants uploaded again");
        cache.checkDeviceTable();
    };
    configure(); require(cache.flush(),"initial constants not uploaded"); advance(0); advance(4e-7);
    // Change the region map through the supported configuration API.
    positions = scalar(1) - positions;
    configure();
    require(cache.flush(),"region reconfiguration did not invalidate residency");
    advance(1.6e-6);

    IStringStream gradientInput("beta 0; scalingMin 0.99; scalingMax 1.01; variables ("
        +host->constantVariableNames()[5]+");");
    dictionary gradient(gradientInput);
    host->configureGradientAxisHeterogeneity(positions,gradient);
    gpu->configureGradientAxisHeterogeneity(positions,gradient);
    cache.configureGradientAxisHeterogeneity(positions,gradient);
    require(cache.flush(),"gradient configuration did not invalidate residency");
    advance(2e-6);
    cache.reallocate(); require(cache.flush(),"reallocation reused invalid resident revision");
    cache.checkDeviceTable(); advance(2e-6);
    Info<< "HETEROGENEOUS_CASE_PASS " << name << ' ' << method
        << " sex=" << sex << " solveVm=" << solveVm << " cells=" << cells << endl;
}


#endif
