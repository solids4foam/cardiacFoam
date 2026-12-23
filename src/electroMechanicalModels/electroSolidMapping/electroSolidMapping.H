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
    Foam::electroSolidMapping

Description
    Base class for passing cell values between the electro and solid meshes,
    as solids4foam's interfaceToInterfaceMapping does between interfaces.

SourceFiles
    electroSolidMapping.C
\*---------------------------------------------------------------------------*/

#ifndef electroSolidMapping_H
#define electroSolidMapping_H

#include "fvMesh.H"
#include "autoPtr.H"
#include "runTimeSelectionTables.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                    Class electroSolidMapping Declaration
\*---------------------------------------------------------------------------*/

class electroSolidMapping
{
    // Private data

        //- Electro mesh
        const fvMesh& electroMesh_;

        //- Solid mesh
        const fvMesh& solidMesh_;


    // Private Member Functions

        //- Disallow default bitwise copy construct
        electroSolidMapping(const electroSolidMapping&) = delete;

        //- Disallow default bitwise assignment
        void operator=(const electroSolidMapping&) = delete;


protected:

    // Protected Member Functions

        //- True if the points were read from a later time than the faces: a
        //  solid that moves its mesh writes the deformed points
        static bool movedOnDisk(const fvMesh& mesh);

        //- Stop unless the fields have one value per cell of their mesh
        void checkFieldSizes
        (
            const scalarField& electroField,
            const scalarField& solidField
        ) const;


public:

    //- Runtime type information
    TypeName("electroSolidMapping");


    // Declare run-time constructor selection table

        declareRunTimeSelectionTable
        (
            autoPtr,
            electroSolidMapping,
            dictionary,
            (
                const dictionary& dict,
                const fvMesh& electroMesh,
                const fvMesh& solidMesh
            ),
            (dict, electroMesh, solidMesh)
        );


    // Constructors

        //- Construct from the two meshes
        electroSolidMapping
        (
            const dictionary& dict,
            const fvMesh& electroMesh,
            const fvMesh& solidMesh
        );


    // Selectors

        //- Select from the entry electroSolidMapping of dict
        static autoPtr<electroSolidMapping> New
        (
            const dictionary& dict,
            const fvMesh& electroMesh,
            const fvMesh& solidMesh
        );


    // Destructor

        virtual ~electroSolidMapping()
        {}


    // Member Functions

        // Access

            //- Return the electro mesh
            const fvMesh& electroMesh() const
            {
                return electroMesh_;
            }

            //- Return the solid mesh
            const fvMesh& solidMesh() const
            {
                return solidMesh_;
            }

            //- Return the points of the undeformed mesh
            static pointField referencePoints(const fvMesh& mesh);


        // Mapping
        //  A mapping sets every value of the field it returns: the previous
        //  values can be in other units

            //- Map the active tension of the electro cells to the solid cells
            virtual void electroToSolid
            (
                const scalarField& electroField,
                scalarField& solidField
            ) const = 0;

            //- Map the fibre stretch of the solid cells to the electro cells
            virtual void solidToElectro
            (
                const scalarField& solidField,
                scalarField& electroField
            ) const = 0;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
