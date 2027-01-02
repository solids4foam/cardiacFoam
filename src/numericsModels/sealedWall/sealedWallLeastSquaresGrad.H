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
    Foam::fv::sealedWallLeastSquaresGrad

Description
    Least-squares gradient of a potential with sealed walls
    (sealedWallLeastSquares).

SourceFiles
    sealedWallLeastSquaresGrad.C

Author
    Simao Nieto de Castro, UCD.
\*---------------------------------------------------------------------------*/

#ifndef Foam_sealedWallLeastSquaresGrad_H
#define Foam_sealedWallLeastSquaresGrad_H

#include "gradScheme.H"

namespace Foam
{
namespace fv
{

class sealedWallLeastSquaresGrad
:
    public fv::gradScheme<scalar>
{
    // Private Data

        //- pointNeighbours: condition limit of the face-neighbour fit;
        //- zero: off
        scalar maxCondition_;


public:

    //- Runtime type information
    TypeName("sealedWallLeastSquares");


    // Constructors

        //- Construct from mesh and Istream
        sealedWallLeastSquaresGrad(const fvMesh& mesh, Istream& is);


    // Member Functions

        //- Return the gradient of the given field to the gradScheme::grad
        //- for optional caching
        virtual tmp<volVectorField> calcGrad
        (
            const volScalarField& vsf,
            const word& name
        ) const;
};


} // End namespace fv
} // End namespace Foam

#endif

// ************************************************************************* //
