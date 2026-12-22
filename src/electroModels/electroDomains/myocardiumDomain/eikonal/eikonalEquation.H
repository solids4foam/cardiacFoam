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
    Foam::eikonalEquation

Description
    The discrete eikonal equation of the activation time, in advection-diffusion
    or diffusion form.

SourceFiles
    eikonalEquation.C
\*---------------------------------------------------------------------------*/

#ifndef eikonalEquation_H
#define eikonalEquation_H

#include "fvMatrices.H"
#include "volFields.H"
#include "surfaceFields.H"
#include "Switch.H"

namespace Foam
{

class eikonalEquation
{
    volScalarField& T_;
    const volTensorField& M_;
    const dimensionedScalar& c0_;
    const Switch advection_;
    const Switch conormal_;
    const Switch sealed_;

    volVectorField gradT_;
    volVectorField w_;
    volScalarField G_;
    volVectorField a_;
    volVectorField u_;
    surfaceScalarField phiU_;
    volScalarField divPhiU_;

    //- Face metric of the step, with the sealed patches insulated
    tmp<surfaceTensorField> tMf_;

    eikonalEquation(const eikonalEquation&) = delete;
    void operator=(const eikonalEquation&) = delete;

public:

    //- Construct for T with metric M and front coefficient c0; advection, conormal
    //  and sealed select the form, its stabilisation and the insulated patches
    eikonalEquation
    (
        volScalarField& T,
        const volTensorField& M,
        const dimensionedScalar& c0,
        const Switch advection,
        const Switch conormal,
        const Switch sealed
    );

    //- Is it the advection-diffusion form?
    bool advection() const
    {
        return advection_;
    }

    //- Fix the face metric for the solves of a step
    void beginStep();

    //- The equation at the current T, without relaxation or held cells
    tmp<fvScalarMatrix> assemble(const volScalarField& S);

    //- Solve with the linear solver of the form
    void solve(fvScalarMatrix& eqn) const;

    //- Report the face Peclet number of the last assembly
    //  (advection-diffusion form)
    void reportPeclet() const;
};

} // End namespace Foam

#endif

// ************************************************************************* //
