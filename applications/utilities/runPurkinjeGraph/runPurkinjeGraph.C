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

Application
    runPurkinjeGraph

Description
    Advance a graph-backed Purkinje conductionSystemDomain without myocardium
    coupling. This is a diagnostic utility for checking 1D graph evolution.

Author
    Simao Nieto de Castro. All rights reserved.
\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "electroDictionaries.H"
#include "conductionSystemDomain.H"

using namespace Foam;

namespace
{

//- The entry name of conductionSystemProperties, or its only entry
const dictionary& selectNetwork
(
    const dictionary& networks,
    const word& requestedName,
    word& selectedName
)
{
    wordList names;
    for (const entry& e : networks)
    {
        if (e.isDict() && !e.keyword().starts_with('_'))
        {
            names.append(e.keyword());
        }
    }

    if (requestedName.size())
    {
        if (!names.found(requestedName))
        {
            FatalIOErrorInFunction(networks)
                << "-network " << requestedName << " is not an entry of "
                << "conductionSystemProperties. Entries: " << names
                << exit(FatalIOError);
        }

        selectedName = requestedName;
    }
    else if (names.size() == 1)
    {
        selectedName = names.first();
    }
    else
    {
        FatalIOErrorInFunction(networks)
            << "conductionSystemProperties holds " << names.size()
            << " conduction networks " << names << "; name one with "
            << "-network <name>."
            << exit(FatalIOError);
    }

    return networks.subDict(selectedName);
}

} // End anonymous namespace


int main(int argc, char *argv[])
{
    argList::addNote
    (
        "Advance a graph-backed Purkinje conductionSystemDomain without "
        "constructing myocardium coupling."
    );

    argList::noParallel();
    argList::addOption
    (
        "network",
        "name",
        "Entry of conductionSystemProperties to run (default: the only one)"
    );

    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"

    const electroDictionaries dictionaries(runTime);

    word selectedDomainName;
    const dictionary& domainDict =
        selectNetwork
        (
            dictionaries.conductionSystem(),
            args.getOrDefault<word>("network", word::null),
            selectedDomainName
        );

    Info<< nl
        << "Running Purkinje graph domain '" << selectedDomainName << "'"
        << " without myocardium coupling" << nl
        << "  deltaT:  " << runTime.deltaTValue() << nl
        << "  endTime: " << runTime.endTime().value() << nl
        << endl;

    autoPtr<conductionSystemDomain> conductionDomain
    (
        conductionSystemDomain::New
        (
            mesh,
            selectedDomainName,
            domainDict,
            runTime.deltaTValue()
        )
    );

    conductionDomain->write();

    while (runTime.run())
    {
        ++runTime;

        Info<< "Time = " << runTime.timeName() << nl << endl;

        conductionDomain->advance
        (
            runTime.value() - runTime.deltaTValue(),
            runTime.deltaTValue()
        );

        if (runTime.outputTime())
        {
            conductionDomain->write();
        }

        Info<< "ExecutionTime = " << runTime.elapsedCpuTime() << " s"
            << "  ClockTime = " << runTime.elapsedClockTime() << " s"
            << nl << endl;
    }

    conductionDomain->end();

    Info<< nl << "End" << nl << endl;

    return 0;
}


// ************************************************************************* //
