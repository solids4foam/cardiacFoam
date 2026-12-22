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
    Foam::electroSolidMappings::directMapElectroSolidMapping

Description
    Mapping between two copies of one mesh: cell i of the electro mesh is
    cell i of the solid mesh, on every processor. This is checked at
    construction (see conformingRegions).

SourceFiles
    directMapElectroSolidMapping.C
\*---------------------------------------------------------------------------*/

#ifndef directMapElectroSolidMapping_H
#define directMapElectroSolidMapping_H

#include "electroSolidMapping.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

namespace electroSolidMappings
{

/*---------------------------------------------------------------------------*\
               Class directMapElectroSolidMapping Declaration
\*---------------------------------------------------------------------------*/

class directMapElectroSolidMapping
:
    public electroSolidMapping
{
public:

    //- Runtime type information
    TypeName("directMap");


    // Constructors

        //- Construct from the two meshes
        directMapElectroSolidMapping
        (
            const dictionary& dict,
            const fvMesh& electroMesh,
            const fvMesh& solidMesh
        );


    // Destructor

        virtual ~directMapElectroSolidMapping()
        {}


    // Member Functions

        //- Copy cell values of the electro mesh to the solid mesh
        virtual void electroToSolid
        (
            const scalarField& electroField,
            scalarField& solidField
        ) const;

        //- Copy cell values of the solid mesh to the electro mesh
        virtual void solidToElectro
        (
            const scalarField& solidField,
            scalarField& electroField
        ) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace electroSolidMappings

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
