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
    leadFieldAdjoint

Description
    The explicit part C of the lead-field conductor's operator A = M + C, and the
    checks of the adjoint solve A^T z = e.

SourceFiles
    leadFieldAdjoint.C

Author
    Simao Nieto de Castro. All rights reserved.
\*---------------------------------------------------------------------------*/

#ifndef leadFieldAdjoint_H
#define leadFieldAdjoint_H

#include "leadFieldConductor.H"
#include "probedOperator.H"
#include "fvMatrices.H"

namespace Foam
{

class leadFieldAdjoint
{
    const leadFieldConductor& lfc_;

    // Tolerance of the residual and pin checks
    const scalar residualTolerance_;

    // Probe fields: base phiE with the lead-field patch types and its heart
    // companion
    mutable autoPtr<volScalarField> probePtr_;
    mutable autoPtr<volScalarField> heartProbePtr_;

    autoPtr<probedOperator> CPtr_;

    // C x assembled on x
    tmp<scalarField> assembledC(const scalarField& x) const;

    // Field of the cell centres (seed 1, 2, 3, ...)
    tmp<scalarField> centreField(const label seed) const;

    void checkLinearity() const;
    void checkReproduction() const;
    void checkTranspose() const;


public:

    //- Probe C of lfc's conductor and check it; residualTolerance is the
    //  tolerance of the residual and pin checks
    leadFieldAdjoint
    (
        const leadFieldConductor& lfc,
        const scalar residualTolerance
    );

    //- The probed explicit part C
    const probedOperator& C() const
    {
        return CPtr_();
    }

    leadFieldAdjoint(const leadFieldAdjoint&) = delete;
    void operator=(const leadFieldAdjoint&) = delete;


    //- C^T z
    tmp<scalarField> applyTranspose(const scalarField& z) const
    {
        return CPtr_->applyTranspose(z);
    }

    //- M x with the boundary diagonal and the coupled interfaces of psi
    //  (absolute coefficients and |x| when abs)
    static tmp<scalarField> matrixProduct
    (
        const fvScalarMatrix& M,
        const volScalarField& psi,
        const scalarField& x,
        const bool abs = false
    );

    //- b - A psi of the assembled system at its unknown psi, as the linear
    //  solvers see it
    static tmp<scalarField> systemResidual
    (
        const fvScalarMatrix& eqn,
        const volScalarField& psi
    );

    //- Fatal unless M is symmetric
    void checkSymmetry
    (
        const fvScalarMatrix& M,
        const volScalarField& psi
    ) const;

    //- Fatal unless z solves M z + C^T z = e and, with a pinned cell,
    //  z_r d_r = 1
    void checkSolution
    (
        const fvScalarMatrix& M,
        const volScalarField& z,
        const scalarField& e,
        const bool pinned,
        const label refCell,
        const scalar refDiag
    ) const;
};

} // End namespace Foam

#endif

// ************************************************************************* //
