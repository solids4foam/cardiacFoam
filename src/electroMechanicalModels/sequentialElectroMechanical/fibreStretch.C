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

#include "fibreStretch.H"
#include "fvcGrad.H"

void Foam::fibreStretch
(
    const volVectorField& D,
    const volVectorField& f0,
    scalarField& lambda
)
{
    // Deformation gradient F = I + grad(D)^T (total Lagrangian convention,
    // matching solids4foam mechanicalLaw). The fibre stretch follows from
    // lambda^2 = f0 & C & f0 = (F & f0) & (F & f0), i.e. lambda = mag(F & f0).
    const volTensorField gradD(fvc::grad(D));

    forAll(lambda, cellI)
    {
        const tensor F(I + gradD[cellI].T());
        lambda[cellI] = mag(F & f0[cellI]);
    }
}

// ************************************************************************* //
