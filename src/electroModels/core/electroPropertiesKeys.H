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
    Foam::electroPropertiesKeys

Description
    The keywords each block of electroProperties accepts, checked once when
    the electro model is built so that a misspelt or invented keyword stops
    the run.

    Blocks whose keywords depend on a selected model are not checked here:
    verificationModel, ionicConstantOverrides, constants, initialStates,
    ODESolver, electrodePositions, groundPatches, surfaceCurrentPatches and
    the restitution solver's stimulus.

SourceFiles
    electroPropertiesKeys.C
\*---------------------------------------------------------------------------*/

#ifndef electroPropertiesKeys_H
#define electroPropertiesKeys_H

#include "dictionary.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace electroPropertiesKeys
{

//- Check electroProperties: its top-level keys, the torso block, the
//  ecgDomains entries (the keys of each entry's ecgSolver) and the
//  <solverType>Coeffs block.
void check(const dictionary& electroProperties, const word& solverType);

//- The selected myocardium solver: the myocardiumSolver entry of the
//  top-level electroProperties; fatal when it is missing. The one place,
//  with myocardiumCoeffs, that readers holding only the dictionary (the
//  utilities, the lead-field conductor, the bath domain, eikonalECG) learn
//  the selection from. A running model passes its solver type explicitly
//  (electroModel::myocardiumSolverType).
//  Inline, so that utilities not linked to libelectroModels can use it.
inline word myocardiumSolverType(const dictionary& electroProperties)
{
    if (!electroProperties.found("myocardiumSolver"))
    {
        FatalIOErrorInFunction(electroProperties)
            << "Expected 'myocardiumSolver' in electroProperties." << nl
            << "For example:" << nl
            << "  myocardiumSolver monodomainSolver;" << nl
            << "  monodomainSolverCoeffs" << nl
            << "  {" << nl
            << "      ionicModel TNNP;" << nl
            << "      ..." << nl
            << "  }" << nl
            << exit(FatalIOError);
    }

    return electroProperties.get<word>("myocardiumSolver");
}

//- The <myocardiumSolver>Coeffs block of the top-level electroProperties;
//  fatal when either is missing
inline const dictionary& myocardiumCoeffs(const dictionary& electroProperties)
{
    const word solverType(myocardiumSolverType(electroProperties));
    const word coeffsName(solverType + "Coeffs");

    const dictionary* coeffsPtr = electroProperties.findDict(coeffsName);

    if (!coeffsPtr)
    {
        FatalIOErrorInFunction(electroProperties)
            << "Expected sub-dictionary '" << coeffsName
            << "' in electroProperties for myocardiumSolver '"
            << solverType << "'." << nl
            << "For example:" << nl
            << "  myocardiumSolver " << solverType << ";" << nl
            << "  " << coeffsName << nl
            << "  {" << nl
            << "      ionicModel TNNP;" << nl
            << "      ..." << nl
            << "  }" << nl
            << exit(FatalIOError);
    }

    return *coeffsPtr;
}

} // End namespace electroPropertiesKeys
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
