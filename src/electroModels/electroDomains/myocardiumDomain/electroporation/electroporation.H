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

Class
    Foam::electroporation

Description
    Membrane electroporation current of DeBruin and Krassowska: the pore
    density N and the pore current Iep = N i_pore(Vm). The current reverses
    at Vm = 0, so it enters the Vm equation as the implicit coefficient
    chi N i_pore(Vm)/Vm. Selected by an 'electroporation' sub-dictionary of
    the myocardium solver coefficients. With currentFreeVm > 0 only the pores
    above the equilibrium density at that |Vm| carry current. See README.md.

SourceFiles
    electroporation.C

\*---------------------------------------------------------------------------*/

#ifndef electroporation_H
#define electroporation_H

#include "volFields.H"
#include "autoPtr.H"

namespace Foam
{

class electroporation
{
    const scalar alpha_;
    const scalar Vep_;
    const scalar N0_;
    const scalar q_;
    const scalar w0_;
    const scalar n_;
    const scalar FRT_;

    //- Conductance of one pore at small Vm, pi rp^2 sigma/h (S)
    const scalar poreConductance_;

    //- i_pore/(poreConductance Vm) at v = 0
    const scalar shapeAtZero_;

    //- Largest (Vm/Vep)^2 in the density update: exp(q uMax) stays finite
    const scalar uMax_;

    //- Pores up to this density carry no current (1/m^2)
    scalar currentFreeDensity_;

    //- Pore density (1/m^2); negative until set from the equilibrium of Vm
    volScalarField poreDensity_;

    //- (w0 exp(w0 - x) - x)/(w0 - x)
    scalar barrier(const scalar x) const;

    //- i_pore/(poreConductance Vm) at v = Vm F/(R T)
    scalar shape(const scalar v) const;

    //- Equilibrium pore density at Vm
    scalar equilibrium(const scalar Vm) const;

    //- Pore density that carries current
    scalar conducting(const scalar N) const
    {
        return max(N - currentFreeDensity_, scalar(0));
    }


public:

    electroporation
    (
        const dictionary& dict,
        const fvMesh& mesh,
        const IOobject::readOption readOption
    );

    //- Null unless electroProperties holds an 'electroporation' sub-dictionary
    static autoPtr<electroporation> New
    (
        const dictionary& electroProperties,
        const fvMesh& mesh,
        const IOobject::readOption readOption
    );

    volScalarField& poreDensity()
    {
        return poreDensity_;
    }

    const volScalarField& poreDensity() const
    {
        return poreDensity_;
    }

    //- Advance N over dt with Vm held at its value at the start of the step
    void advance(const volScalarField& Vm, const scalar dt);

    //- Add chi N i_pore(Vm)/Vm to the implicit Vm source coefficient
    void addImplicitCoeff
    (
        volScalarField& coeff,
        const volScalarField& Vm,
        const dimensionedScalar& chi
    ) const;

    //- Iep (A/m^2)
    tmp<volScalarField> current(const volScalarField& Vm) const;
};

} // End namespace Foam

#endif
