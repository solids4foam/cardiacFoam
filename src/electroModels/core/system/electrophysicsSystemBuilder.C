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

#include "electrophysicsSystemBuilder.H"
#include "conductionSystemDomain.H"
#include "ecgDomain.H"
#include "electroDomainCoupler.H"
#include "extracellularPotentialDomain.H"
#include "electroDictionaryKeys.H"
#include "heartPhiETrace.H"
#include "electrophysicsAdvanceScheme.H"
#include "error.H"

#include "DynamicList.H"
#include "HashTable.H"

namespace Foam
{
namespace electrophysicsSystemBuilder
{

void configureMyocardiumDomain
(
    electrophysicsSystem&       system,
    const fvMesh&               mesh,
    const electroDictionaries&  dictionaries,
    scalar                      initialDeltaT
)
{
    const torsoCoupling::type coupling = dictionaries.torsoCoupling();
    const dictionary* conductionSystemPtr = dictionaries.conductionSystemPtr();

    system.setMyocardium
    (
        myocardiumDomainInterface::New
        (
            mesh,
            dictionaries.myocardiumSolver(),
            dictionaries.myocardium(),
            dictionaries.ionicPtr() ? &dictionaries.cellModel() : nullptr,
            conductionSystemPtr ? *conductionSystemPtr : dictionary::null,
            initialDeltaT,
            coupling == torsoCoupling::type::bath
        ).ptr()
    );

    // The heart phiE of a bidomain at the heart-torso wall:
    // bathHeartPhiETrace is required with a torso and rejected without one
    if (system.myocardium().hasExtracellularPotential())
    {
        (void)heartPhiETrace::read(dictionaries.myocardium(), coupling);
    }
}


void configureAdvanceScheme
(
    electrophysicsSystem& system,
    const dictionary&     myocardium
)
{
    system.setAdvanceScheme
    (
        electrophysicsAdvanceScheme::New(myocardium).ptr()
    );
}


void configureBathPotentialDomain
(
    electrophysicsSystem&       system,
    const fvMesh&               mesh,
    const electroDictionaries&  dictionaries
)
{
    system.clearPotentialDomain();

    if (dictionaries.torsoCoupling() != torsoCoupling::type::bath)
    {
        return;
    }

    if (!system.hasMyocardium())
    {
        FatalErrorInFunction
            << "configureBathPotentialDomain requires the myocardium domain "
            << "to be configured first."
            << exit(FatalError);
    }

    if (!system.myocardium().hasExtracellularPotential())
    {
        FatalIOErrorInFunction(dictionaries.root())
            << "torsoCoupling bath solves phiE of the heart and the torso "
            << "together, which needs myocardiumSolver bidomainSolver; this "
            << "myocardium has no extracellular potential. Use torsoCoupling "
            << "leadField for a one-way torso ECG of a monodomainSolver heart."
            << exit(FatalIOError);
    }

    system.setPotentialDomain
    (
        new extracellularPotentialDomain
        (
            mesh,
            system.myocardium(),
            dictionaries.myocardium(),
            dictionaries.torso()
        )
    );
}


void configureConductionDomains
(
    electrophysicsSystem&       system,
    const fvMesh&               mesh,
    const electroDictionaries&  dictionaries,
    scalar                      initialDeltaT
)
{
    system.clearConductionDomains();
    system.clearConductionCouplings();

    const dictionary* networksPtr = dictionaries.conductionSystemPtr();

    if (!networksPtr)
    {
        return;
    }

    const dictionary& networks = *networksPtr;
    const fileName file
    (
        dictionaries.relativePath(electroDictionaryKeys::conductionSystemFile)
    );

    DynamicList<word> networkNames;
    DynamicList<const dictionary*> networkDicts;

    for (const entry& e : networks)
    {
        if (e.isDict() && !e.keyword().starts_with('_'))
        {
            networkNames.append(e.keyword());
            networkDicts.append(&e.dict());
        }
    }

    if (networkNames.empty())
    {
        FatalIOErrorInFunction(networks)
            << file << " holds no conduction network, but electroProperties "
            << "sets conductionSystem yes."
            << exit(FatalIOError);
    }

    // One network: its root stimulus is the start of activation, and its
    // outputs (purkinjeNetwork.dat, ...) have fixed names
    if (networkNames.size() > 1)
    {
        FatalIOErrorInFunction(networks)
            << file << " holds " << networkNames.size()
            << " conduction networks " << networkNames
            << ", but only one conduction network domain is supported."
            << exit(FatalIOError);
    }

    forAll(networkNames, i)
    {
        const word& networkName = networkNames[i];
        const dictionary& networkDict = *networkDicts[i];

        // The domain of conductionSystemDomain, solved by conductionSystemSolver
        autoPtr<conductionSystemDomain> networkPtr
        (
            conductionSystemDomain::New
            (
                mesh,
                networkName,
                networkDict,
                initialDeltaT
            )
        );

        conductionSystemDomain& network = networkPtr.ref();
        system.appendConductionDomain(networkPtr.ptr());

        // A network that no coupling links to the myocardium would be
        // advanced without ever activating it
        const dictionary* couplingPtr = networkDict.findDict("coupling");

        if (!couplingPtr)
        {
            FatalIOErrorInFunction(networkDict)
                << "Conduction network '" << networkName << "' of " << file
                << " has no coupling sub-dictionary that links it to the "
                << "myocardium."
                << exit(FatalIOError);
        }

        // The coupler of its electroDomainCoupler
        system.appendConductionCoupling
        (
            electroDomainCoupler::New
            (
                system.myocardium(),
                network,
                *couplingPtr
            ).ptr()
        );
    }
}


void configureECGDomains
(
    electrophysicsSystem&       system,
    const myocardiumDomainInterface& myocardium,
    const electroStateProvider* potentialStateProviderPtr,
    const electroDictionaries&  dictionaries
)
{
    system.endECGDomains();
    system.clearECGDomains();

    DynamicList<word> ecgDomainNames;
    DynamicList<const dictionary*> ecgDomainDicts;
    const dictionary* sharedElectrodePositionsPtr = nullptr;

    if (const dictionary* ecgPtr = dictionaries.ecgPtr())
    {
        sharedElectrodePositionsPtr = ecgPtr->findDict("electrodePositions");

        for (const entry& e : *ecgPtr)
        {
            if
            (
                !e.isDict()
             || e.keyword() == "electrodePositions"
             || e.keyword().starts_with('_')
            )
            {
                continue;
            }

            ecgDomainNames.append(e.keyword());
            ecgDomainDicts.append(&e.dict());
        }
    }

    HashTable<ecgDomain*> ecgDomainsByName(ecgDomainNames.size());

    // Each ecgSolver is selected by at most one domain: its output file
    // (pseudoECG.dat, torsoECG.dat, eikonalECG.dat) is named after the solver
    HashTable<word> ecgDomainBySolverType(ecgDomainNames.size());

    forAll(ecgDomainNames, i)
    {
        const word& domainName = ecgDomainNames[i];
        const dictionary& domainDict = *ecgDomainDicts[i];

        // The solver says what it reads and which myocardium it needs
        autoPtr<ecgSolver> solverPtr(ecgSolver::New(domainDict, dictionaries));
        const word ecgSolverType(solverPtr->type());

        if (ecgDomainsByName.found(domainName))
        {
            FatalErrorInFunction
                << "Duplicate ECG domain name '" << domainName
                << "' while configuring post-myocardium domains."
                << exit(FatalError);
        }

        if (ecgDomainBySolverType.found(ecgSolverType))
        {
            FatalErrorInFunction
                << "ECG domains '" << ecgDomainBySolverType[ecgSolverType]
                << "' and '" << domainName << "' both select ecgSolver "
                << ecgSolverType << ". Each ecgSolver can be selected by one "
                << "ECG domain, which holds all its electrodes."
                << exit(FatalError);
        }

        solverPtr->checkMyocardium(myocardium, domainName);
        ecgDomainBySolverType.insert(ecgSolverType, domainName);

        const electroStateProvider* stateProviderPtr =
            solverPtr->source() == ecgSolver::stateSource::bath
          ? potentialStateProviderPtr
          : &myocardium;

        if (!stateProviderPtr)
        {
            FatalErrorInFunction
                << "ECG domain '" << domainName << "' selects ecgSolver "
                << ecgSolverType << ", which reads the bath potential "
                << "(torsoCoupling bath), but no bath domain is configured."
                << exit(FatalError);
        }

        ecgDomain* domainPtr =
            new ecgDomain
            (
                *stateProviderPtr,
                std::move(solverPtr),
                domainDict,
                domainName,
                sharedElectrodePositionsPtr
            );

        ecgDomainsByName.insert(domainName, domainPtr);
        system.appendECGDomain(domainPtr);
    }
}

} // End namespace electrophysicsSystemBuilder
} // End namespace Foam

// ************************************************************************* //
