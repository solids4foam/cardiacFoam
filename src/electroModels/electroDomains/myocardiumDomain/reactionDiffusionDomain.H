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
    reactionDiffusionDomain

Description
    Interface of a myocardium domain whose step splits into a reaction and a
    diffusion part, for a bath that solves phiE between them.

\*---------------------------------------------------------------------------*/

#ifndef reactionDiffusionDomain_H
#define reactionDiffusionDomain_H

#include "volFields.H"
#include "pimpleControl.H"

namespace Foam
{

class electroVerificationModel;

class reactionDiffusionDomain
{
public:

    virtual ~reactionDiffusionDomain() = default;

    //- Advance the cells over [t0, t0+dt] at the current Vm
    virtual void solveReactionStep(scalar t0, scalar dt) = 0;

    //- Solve Vm(t0+dt) to convergence
    virtual void solveDiffusionStep
    (
        scalar t0,
        scalar dt,
        pimpleControl* pimplePtr
    ) = 0;

    //- Solve the implicit diffusion equation once for the coupled
    //  bath-PDE predictor/corrector; it must not advance the cells or
    //  physical time.
    virtual void solveDiffusionStepOnce
    (
        scalar t0,
        scalar dt,
        pimpleControl* pimplePtr
    ) = 0;

    //- Complete the split step over [t0, t0+dt] once Vm(t0+dt) is solved
    virtual void finalizeDiffusionStep(scalar t0, scalar dt) = 0;

    //- Read the bath domain's heart phiE (heart mesh) in the myocardium
    //  solver in place of an own phiE
    virtual void bindExternalPhiE(const volScalarField& heartPhiE) = 0;

    //- Verification only: grant the bath's global phiE (base mesh) to this
    //  domain's verification model, which writes the manufactured initial
    //  values into it; heartCellMap maps heart to base cells. Nothing to do
    //  without a verification model.
    virtual void bindVerificationPhiE
    (
        volScalarField& globalPhiE,
        const labelUList& heartCellMap
    ) = 0;

    virtual void unbindExternalPhiE() = 0;

    //- Verification model of this domain, or nullptr
    virtual const electroVerificationModel* verificationModel() const = 0;
};

} // End namespace Foam

#endif

// ************************************************************************* //
