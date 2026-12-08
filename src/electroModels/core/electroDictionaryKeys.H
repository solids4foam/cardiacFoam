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
    Foam::electroDictionaryKeys

Description
    The keywords each electro dictionary accepts, one check per file, so
    that a misspelt, invented or unread keyword stops the run. A dictionary
    of a selected model accepts the keywords that model reads; a keyword
    that another model or another file reads is reported with its reader or
    the file it belongs in.

        electroProperties            myocardiumSolver and the declaration
                                     of the optional dictionaries
        myocardiumProperties         by myocardiumSolver; Gi and Ge of
                                     monodomainSolver only with
                                     torsoCoupling leadField, and
                                     bathPredictorCorrector only with
                                     torsoCoupling bath
        ionicProperties              the cell model of the myocardium
        conductionSystemProperties   one entry per conduction network, by
                                     its conductionSystemSolver (ionic
                                     only for monodomain1DSolver); its
                                     coupling by its electroDomainCoupler
        torsoProperties              the passive conductor around the heart
        ecgProperties                one entry per ECG domain, by its
                                     ecgSolver
        activeTensionProperties      the active-tension model

    Blocks whose keywords depend on a selected model are not checked:
    verificationModel, ionicConstantOverrides, constants, initialStates,
    ODESolver, electrodePositions, groundPatches, surfaceCurrentPatches and
    the restitution solver's stimulus.

SourceFiles
    electroDictionaryKeys.C
\*---------------------------------------------------------------------------*/

#ifndef electroDictionaryKeys_H
#define electroDictionaryKeys_H

#include "dictionary.H"
#include "fileName.H"
#include "torsoCoupling.H"
#include "wordList.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace electroDictionaryKeys
{

//- File names of the electro dictionaries
extern const word rootFile;
extern const word myocardiumFile;
extern const word ionicFile;
extern const word conductionSystemFile;
extern const word torsoFile;
extern const word ecgFile;
extern const word activeTensionFile;

//- The myocardiumSolver values: singleCellSolver and the tissue solvers
const wordList& myocardiumSolvers();

//- True for monodomainSolver, bidomainSolver and eikonalSolver
bool tissueSolver(const word& myocardiumSolver);

//- True for the solvers that integrate a cell model (all but eikonalSolver)
bool integratesCellModel(const word& myocardiumSolver);

//- Check electroProperties: the keys of the solver kind, all required
void checkRoot
(
    const dictionary& root,
    const word& myocardiumSolver,
    const fileName& directory
);

//- Check myocardiumProperties against the table of myocardiumSolver, with
//  the keys it reads only with one torsoCoupling
void checkMyocardium
(
    const dictionary& myocardium,
    const word& myocardiumSolver,
    const torsoCoupling::type coupling,
    const fileName& directory
);

//- Check ionicProperties
void checkIonic(const dictionary& ionic, const fileName& directory);

//- Check conductionSystemProperties: each network entry by its
//  conductionSystemSolver, its coupling by its electroDomainCoupler
void checkConductionSystem
(
    const dictionary& conductionSystem,
    const fileName& directory
);

//- Check torsoProperties; its phiERefPoint only without groundPatches
void checkTorso(const dictionary& torso, const fileName& directory);

//- Check ecgProperties: each ECG domain entry by its ecgSolver
void checkEcg(const dictionary& ecg, const fileName& directory);

//- Check activeTensionProperties
void checkActiveTension
(
    const dictionary& activeTension,
    const fileName& directory
);

//- The files other than file whose table accepts keyword
wordList fileOf(const word& keyword, const word& file);

} // End namespace electroDictionaryKeys
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
