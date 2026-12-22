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

Namespace
    Foam::torsoCoupling

Description
    torsoCoupling of electroProperties (none, bath, leadField): how the
    potential outside the heart is obtained.

SourceFiles
    torsoCoupling.C

Author
    Simao Nieto de Castro. All rights reserved.
\*---------------------------------------------------------------------------*/

#ifndef torsoCoupling_H
#define torsoCoupling_H

#include "dictionary.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace torsoCoupling
{

enum class type
{
    none,
    bath,
    leadField
};

//- The torsoCoupling of electroProperties (required): none, bath or
//  leadField
type read(const dictionary& electroProperties);

//- The keyword of a coupling (none, bath, leadField)
word name(const type coupling);

} // End namespace torsoCoupling
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
