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

#include "electrophysiologyModel.H"
#include "addToRunTimeSelectionTable.H"
#include "electrophysicsSystemBuilder.H"
#include "electroVolumeFieldDomain.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{

defineTypeNameWithName(electrophysiologyModel, "electrophysiologyModel");
defineDebugSwitch(electrophysiologyModel, 0);

//  Registered under each myocardiumSolver value of electroProperties
addNamedToRunTimeSelectionTable
(
    electroModel,
    electrophysiologyModel,
    dictionary,
    monodomainSolver
);

addNamedToRunTimeSelectionTable
(
    electroModel,
    electrophysiologyModel,
    dictionary,
    bidomainSolver
);

addNamedToRunTimeSelectionTable
(
    electroModel,
    electrophysiologyModel,
    dictionary,
    eikonalSolver
);

} // End namespace Foam


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::electrophysiologyModel::electrophysiologyModel
(
    const word& solverType,
    Time& runTime,
    const word& region
)
:
    electroModel(solverType, runTime, region)
{
    // Assemble myocardiumDomain (FVM kernel + ionic model + optional
    // verification) or eikonalMyocardiumDomain for the solver type
    electrophysicsSystemBuilder::configureMyocardiumDomain
    (
        domainSystem_,
        mesh(),
        dictionaries(),
        runTime.deltaTValue()
    );

    readRestartState();

    electrophysicsSystemBuilder::configureAdvanceScheme
    (
        domainSystem_,
        dictionaries().myocardium()
    );

    electrophysicsSystemBuilder::configureBathPotentialDomain
    (
        domainSystem_,
        mesh(),
        dictionaries()
    );

    electrophysicsSystemBuilder::configureConductionDomains
    (
        domainSystem_,
        mesh(),
        dictionaries(),
        runTime.deltaTValue()
    );

    configureECGDomains();

#   include "printElectrophysiologySummary.H"
}


bool Foam::electrophysiologyModel::readRestartState()
{
    return
        domainSystem_.hasMyocardium()
     && domainSystem_.myocardium().readRestartState();
}


void Foam::electrophysiologyModel::writeRestartState() const
{
    if (domainSystem_.hasMyocardium())
    {
        domainSystem_.myocardium().writeRestartState();
    }
}


void Foam::electrophysiologyModel::writeFields(const Time& runTime)
{
    electroModel::writeFields(runTime);
    writeRestartState();
}


void Foam::electrophysiologyModel::setDeltaT(Time& runTime)
{
    if
    (
        domainSystem_.hasMyocardium()
     && domainSystem_.myocardium().applyModelTimeControls(runTime)
    )
    {
        return;
    }

    electroModel::setDeltaT(runTime);
}


// ************************************************************************* //
