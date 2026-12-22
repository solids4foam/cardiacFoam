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
    Foam::fv::limitedCorrectionGaussLaplacianScheme

Description
    Gauss Laplacian whose explicit correction is limited so that diffusion does
    not deepen a local extremum (limitedCorrectionGauss).

SourceFiles
    limitedCorrectionGaussLaplacianScheme.C

Author
    Simao Nieto de Castro, UCD.
\*---------------------------------------------------------------------------*/

#ifndef limitedCorrectionGaussLaplacianScheme_H
#define limitedCorrectionGaussLaplacianScheme_H

#include "gaussLaplacianScheme.H"
#include "Enum.H"

namespace Foam
{
namespace fv
{

/*---------------------------------------------------------------------------*\
            Class limitedCorrectionGaussLaplacianScheme Declaration
\*---------------------------------------------------------------------------*/

template<class GType>
class limitedCorrectionGaussLaplacianScheme
:
    public gaussLaplacianScheme<scalar, GType>
{
public:

    //- Limiter of the two one-sided correction values
    enum class limiterType { MC, vanLeer, minmod, linear };

    static const Enum<limiterType> limiterTypeNames;


private:

    limiterType limiter_;

    //- Extremum band: the cell gradient is scaled by min(1, r/band)
    scalar band_;


    //- Limited value of the one-sided values a, b; w weights a
    inline scalar limit(const scalar a, const scalar b, const scalar w) const;

    //- Face vector S & gamma
    static tmp<surfaceVectorField> SfGamma
    (
        const GeometricField<GType, fvsPatchField, surfaceMesh>& gamma
    );

    //- Correction vector c_f of the face flux
    tmp<surfaceVectorField> correctionVector
    (
        const surfaceVectorField& SfGamma,
        const surfaceScalarField& SfGammaSn
    ) const;

    //- Limited explicit correction flux c_f & grad(psi)
    tmp<surfaceScalarField> limitedCorrection
    (
        const surfaceVectorField& c,
        const volScalarField& vf
    ) const;

    limitedCorrectionGaussLaplacianScheme
    (
        const limitedCorrectionGaussLaplacianScheme&
    ) = delete;

    void operator=(const limitedCorrectionGaussLaplacianScheme&) = delete;


public:

    TypeName("limitedCorrectionGauss");


    // Constructors

        limitedCorrectionGaussLaplacianScheme(const fvMesh& mesh, Istream& is);


    virtual ~limitedCorrectionGaussLaplacianScheme() = default;


    // Member Functions

        virtual tmp<fvScalarMatrix> fvmLaplacian
        (
            const GeometricField<GType, fvsPatchField, surfaceMesh>&,
            const volScalarField&
        );

        virtual tmp<volScalarField> fvcLaplacian
        (
            const GeometricField<GType, fvsPatchField, surfaceMesh>&,
            const volScalarField&
        );
};


} // End namespace fv
} // End namespace Foam

#endif

// ************************************************************************* //
