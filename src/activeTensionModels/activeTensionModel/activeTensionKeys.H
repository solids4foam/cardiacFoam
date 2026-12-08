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
    Foam::activeTensionKeys

Description
    The keywords of constant/activeTensionProperties, the dictionary an
    active-tension model is built from, checked so that a misspelt or
    invented keyword stops the run.

    constants, initialStates and ODESolver depend on the selected model and
    are not checked.

SourceFiles
    activeTensionKeys.C
\*---------------------------------------------------------------------------*/

#ifndef activeTensionKeys_H
#define activeTensionKeys_H

#include "dictionary.H"
#include "wordList.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace activeTensionKeys
{

//- The top-level keywords of activeTensionProperties
const wordList& keys();

//- Check the outputVariables block of activeTensionProperties
void checkBlocks(const dictionary& activeTensionProperties);

//- Check activeTensionProperties: its top-level keywords and checkBlocks
void check(const dictionary& activeTensionProperties);

} // End namespace activeTensionKeys
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
