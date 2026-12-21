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

#include "directMapElectroSolidMapping.H"
#include "conformingRegions.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{

namespace electroSolidMappings
{

defineTypeNameAndDebug(directMapElectroSolidMapping, 0);
addToRunTimeSelectionTable
(
    electroSolidMapping, directMapElectroSolidMapping, dictionary
);


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

directMapElectroSolidMapping::directMapElectroSolidMapping
(
    const dictionary& dict,
    const fvMesh& electroMesh,
    const fvMesh& solidMesh
)
:
    electroSolidMapping(dict, electroMesh, solidMesh)
{
    conformingRegions::check(electroMesh, solidMesh);
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void directMapElectroSolidMapping::electroToSolid
(
    const scalarField& electroField,
    scalarField& solidField
) const
{
    checkFieldSizes(electroField, solidField);
    solidField = electroField;
}


void directMapElectroSolidMapping::solidToElectro
(
    const scalarField& solidField,
    scalarField& electroField
) const
{
    checkFieldSizes(electroField, solidField);
    electroField = solidField;
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace electroSolidMappings

} // End namespace Foam

// ************************************************************************* //
