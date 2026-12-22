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
    Foam::fv::correctedGaussGrad

Description
    Gauss gradient with skewness-corrected face values (correctedGauss), after
    Syrakos et al. (2017), doi:10.1016/j.compfluid.2017.09.005.

SourceFiles
    correctedGaussGrad.C
    correctedGaussGrads.C
\*---------------------------------------------------------------------------*/

#ifndef correctedGaussGrad_H
#define correctedGaussGrad_H

#include "gradScheme.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace fv
{

/*---------------------------------------------------------------------------*\
                     Class correctedGaussGrad Declaration
\*---------------------------------------------------------------------------*/

template<class Type>
class correctedGaussGrad
:
    public fv::gradScheme<Type>
{
    // Private Data

        //- Corrections per call
        label nCorr_;

        //- Under-relaxation of each correction
        scalar relax_;

        //- Relative-change tolerance (0: run nCorr corrections)
        scalar tolerance_;

        //- Normalise by sum_f S_f (c_f - c_P) (true) or by the volume
        bool tensorNormalisation_;

        //- Start from the stored gradient of the same name when found
        bool lagged_;


    // Private Member Functions

        //- No copy construct
        correctedGaussGrad(const correctedGaussGrad&) = delete;

        //- No copy assignment
        void operator=(const correctedGaussGrad&) = delete;


public:

    //- Runtime type information
    TypeName("correctedGauss");


    // Constructors

        //- Construct from mesh and Istream
        correctedGaussGrad(const fvMesh& mesh, Istream& schemeData);


    // Member Functions

        //- Return the gradient of the given field to the gradScheme::grad
        //  for optional caching
        virtual tmp
        <
            GeometricField
            <typename outerProduct<vector, Type>::type, fvPatchField, volMesh>
        > calcGrad
        (
            const GeometricField<Type, fvPatchField, volMesh>& vsf,
            const word& name
        ) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
    #include "correctedGaussGrad.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
