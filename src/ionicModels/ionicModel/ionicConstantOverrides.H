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
    Foam::ionicConstantOverrides

Description
    The ionicConstantOverrides of an ionic model dictionary: scale and set
    operations on the model constants, global, per tissue or per region.

SourceFiles
    ionicConstantOverrides.C

\*---------------------------------------------------------------------------*/

#ifndef ionicConstantOverrides_H
#define ionicConstantOverrides_H

#include "scalarField.H"
#include "dictionary.H"
#include "wordList.H"

namespace Foam
{
namespace ionicConstantOverrides
{

    void apply
    (
        scalarField& constants,
        const char* const constantNames[],
        label nConstants,
        const dictionary& dict,
        const word& modelName
    );

    void apply
    (
        scalarField& constants,
        const char* const constantNames[],
        label nConstants,
        const dictionary& dict,
        const word& modelName,
        label tissueFlag
    );

    void apply
    (
        scalarField& constants,
        const char* const constantNames[],
        label nConstants,
        const dictionary& dict,
        const word& modelName,
        const word& scopeName,
        const word& baselineScopeName,
        const wordList& knownScopeNames
    );

    word outputSuffix(const dictionary& dict);

} // End namespace ionicConstantOverrides
} // End namespace Foam

#endif

// ************************************************************************* //
