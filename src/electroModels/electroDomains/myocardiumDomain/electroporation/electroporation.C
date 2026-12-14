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

#include "electroporation.H"
#include "mathematicalConstants.H"

namespace Foam
{

namespace
{

// Gas constant (J/(mol K)) and Faraday constant (C/mol)
const scalar gasConstant = 8.314462618;
const scalar faraday = 96485.33212;

} // End anonymous namespace


scalar electroporation::barrier(const scalar x) const
{
    const scalar y = w0_ - x;

    if (mag(y) < 1e-8)
    {
        return 1.0 + w0_;
    }

    return 1.0 + w0_*std::expm1(y)/y;
}


scalar electroporation::shape(const scalar v) const
{
    if (mag(v) < 1e-6)
    {
        return shapeAtZero_;
    }

    // Numerator and denominator divided by exp(v) for v > 0
    if (v > 0)
    {
        return
            -std::expm1(-v)
           /(barrier(n_*v) - barrier(-n_*v)*std::exp(-v));
    }

    return std::expm1(v)/(barrier(n_*v)*std::exp(v) - barrier(-n_*v));
}


scalar electroporation::equilibrium(const scalar Vm) const
{
    return N0_*std::exp(q_*min(sqr(Vm/Vep_), uMax_));
}


electroporation::electroporation
(
    const dictionary& dict,
    const fvMesh& mesh,
    const IOobject::readOption readOption
)
:
    alpha_(dict.getOrDefault<scalar>("alpha", 2e9)),
    Vep_(dict.getOrDefault<scalar>("Vep", 0.126491)),
    N0_(dict.getOrDefault<scalar>("N0", 1.5e9)),
    q_(dict.getOrDefault<scalar>("q", 2.46)),
    w0_(dict.getOrDefault<scalar>("w0", 5.25)),
    n_(dict.getOrDefault<scalar>("n", 0.15)),
    FRT_
    (
        faraday
       /(gasConstant*dict.getOrDefault<scalar>("temperature", 310.0))
    ),
    poreConductance_
    (
        constant::mathematical::pi
       *sqr(dict.getOrDefault<scalar>("poreRadius", 2.5e-9))
       *dict.getOrDefault<scalar>("poreConductivity", 1.3)
       /dict.getOrDefault<scalar>("membraneThickness", 5e-9)
    ),
    shapeAtZero_
    (
        1.0
       /(
            std::exp(w0_)*(1.0 - 2.0*n_ + 2.0*n_/w0_)
          - 2.0*n_/w0_
        )
    ),
    uMax_(700.0/max(q_, 1.0)),
    currentFreeDensity_(0),
    poreDensity_
    (
        IOobject
        (
            "poreDensity",
            mesh.time().timeName(),
            mesh,
            readOption,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar("unset", dimless/dimArea, -1.0),
        "zeroGradient"
    )
{
    const scalar currentFreeVm = dict.getOrDefault<scalar>("currentFreeVm", 0);
    if (currentFreeVm > 0)
    {
        currentFreeDensity_ = equilibrium(currentFreeVm);
    }

    Info<< "electroporation (DeBruin-Krassowska): alpha " << alpha_
        << " Vep " << Vep_ << " N0 " << N0_ << " q " << q_
        << " w0 " << w0_ << " n " << n_
        << " pore conductance " << poreConductance_
        << " current-free pore density " << currentFreeDensity_ << nl;
}


autoPtr<electroporation> electroporation::New
(
    const dictionary& electroProperties,
    const fvMesh& mesh,
    const IOobject::readOption readOption
)
{
    const dictionary* dictPtr = electroProperties.findDict("electroporation");

    if (!dictPtr)
    {
        return nullptr;
    }

    return autoPtr<electroporation>
    (
        new electroporation(*dictPtr, mesh, readOption)
    );
}


void electroporation::advance(const volScalarField& Vm, const scalar dt)
{
    scalarField& N = poreDensity_.primitiveFieldRef();
    const scalarField& V = Vm.primitiveField();

    // dN/dt = a - b N over the step, with a and b at Vm(t0)
    forAll(N, celli)
    {
        if (N[celli] < 0)
        {
            N[celli] = equilibrium(V[celli]);
        }

        // Beyond |Vm| of about 2 V, exp(q u) would overflow; the density
        // there is capped at its value for u = uMax_ (current already
        // dominates Vm by orders of magnitude)
        const scalar u = min(sqr(V[celli]/Vep_), uMax_);
        const scalar a = alpha_*std::exp(u);
        const scalar z = (alpha_/N0_)*std::exp((1.0 - q_)*u)*dt;
        const scalar phi = (z < 1e-12) ? 1.0 : -std::expm1(-z)/z;

        N[celli] = N[celli]*std::exp(-z) + a*dt*phi;
    }

    poreDensity_.correctBoundaryConditions();
}


void electroporation::addImplicitCoeff
(
    volScalarField& coeff,
    const volScalarField& Vm,
    const dimensionedScalar& chi
) const
{
    scalarField& c = coeff.primitiveFieldRef();
    const scalarField& N = poreDensity_.primitiveField();
    const scalarField& V = Vm.primitiveField();
    const scalar factor = chi.value()*poreConductance_;

    forAll(c, celli)
    {
        c[celli] += factor*conducting(N[celli])*shape(FRT_*V[celli]);
    }
}


tmp<volScalarField> electroporation::current(const volScalarField& Vm) const
{
    tmp<volScalarField> tIep
    (
        new volScalarField
        (
            IOobject
            (
                "electroporationCurrent",
                Vm.mesh().time().timeName(),
                Vm.mesh(),
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            Vm.mesh(),
            dimensionedScalar("zero", dimCurrent/dimArea, 0.0),
            "zeroGradient"
        )
    );

    scalarField& I = tIep.ref().primitiveFieldRef();
    const scalarField& N = poreDensity_.primitiveField();
    const scalarField& V = Vm.primitiveField();

    forAll(I, celli)
    {
        I[celli] =
            conducting(N[celli])*poreConductance_*V[celli]*shape(FRT_*V[celli]);
    }

    tIep.ref().correctBoundaryConditions();

    return tIep;
}

} // End namespace Foam
