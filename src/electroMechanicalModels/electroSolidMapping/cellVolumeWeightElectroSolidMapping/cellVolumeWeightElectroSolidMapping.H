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
    Foam::electroSolidMappings::cellVolumeWeightElectroSolidMapping

Description
    Mapping between different meshes of one heart: each cell takes the average
    of the other mesh's cells over their common volume (meshToMesh).

SourceFiles
    cellVolumeWeightElectroSolidMapping.C
\*---------------------------------------------------------------------------*/

#ifndef cellVolumeWeightElectroSolidMapping_H
#define cellVolumeWeightElectroSolidMapping_H

#include "electroSolidMapping.H"
#include "meshToMesh.H"
#include "overrideTypeName.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

namespace electroSolidMappings
{

/*---------------------------------------------------------------------------*\
             Class cellVolumeWeightElectroSolidMapping Declaration
\*---------------------------------------------------------------------------*/

class cellVolumeWeightElectroSolidMapping
:
    public electroSolidMapping
{
    // Private data

        //- Undeformed copies of the meshes; null for a mesh that has not moved
        autoPtr<polyMesh> electroReference_;
        autoPtr<polyMesh> solidReference_;

        //- Cell addressing and weights, from electro (source) to solid (target)
        meshToMesh map_;


    // Private Member Functions

        //- Copy of the mesh at its undeformed points; null if it has not moved
        static autoPtr<polyMesh> referenceMesh(const fvMesh& mesh);

        //- Report the cells without overlap; stop if the meshes are apart
        void checkOverlap() const;

        //- Disallow default bitwise copy construct
        cellVolumeWeightElectroSolidMapping
        (
            const cellVolumeWeightElectroSolidMapping&
        ) = delete;

        //- Disallow default bitwise assignment
        void operator=(const cellVolumeWeightElectroSolidMapping&) = delete;


public:

    //- Runtime type information
    OverrideTypeName("cellVolumeWeight");


    // Constructors

        //- Construct from the two meshes
        cellVolumeWeightElectroSolidMapping
        (
            const dictionary& dict,
            const fvMesh& electroMesh,
            const fvMesh& solidMesh
        );


    // Destructor

        virtual ~cellVolumeWeightElectroSolidMapping()
        {}


    // Member Functions

        //- Map the tension to the solid; 0 in solid cells without overlap
        virtual void electroToSolid
        (
            const scalarField& electroField,
            scalarField& solidField
        ) const override;

        //- Map the stretch to the electro mesh; 1 in cells without overlap
        virtual void solidToElectro
        (
            const scalarField& solidField,
            scalarField& electroField
        ) const override;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace electroSolidMappings

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
