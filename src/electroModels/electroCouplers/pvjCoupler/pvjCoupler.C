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

#include "pvjCoupler.H"
#include "electroDomainInterface.H"
#include "purkinjeModelIO.H"
#include "dictionaryKeyCheck.H"

namespace Foam
{

networkCouplingEndpoint& pvjCoupler::requireTerminalNetworkDomain
(
    electroDomainInterface& secondaryDomain
)
{
    networkCouplingEndpoint* terminalDomain =
        dynamic_cast<networkCouplingEndpoint*>(&secondaryDomain);

    if (!terminalDomain)
    {
        FatalErrorInFunction
            << "Configured network domain does not implement "
            << "networkCouplingEndpoint."
            << exit(FatalError);
    }

    return *terminalDomain;
}


pvjCoupler::CouplingMode pvjCoupler::parseCouplingMode(const word& modeName)
{
    if (modeName == "unidirectional")
    {
        return unidirectional;
    }

    if (modeName == "bidirectional")
    {
        return bidirectional;
    }

    FatalErrorInFunction
        << "Unknown couplingMode '" << modeName << "'. "
        << "Valid options are 'unidirectional' and 'bidirectional'."
        << exit(FatalError);

    return unidirectional;
}


word pvjCoupler::couplingModeName(CouplingMode mode)
{
    return mode == bidirectional ? "bidirectional" : "unidirectional";
}


pvjCoupler::pvjCoupler
(
    tissueCouplingEndpoint& primaryDomain,
    electroDomainInterface& secondaryDomain,
    const dictionary& dict
)
:
    electroDomainCoupler(primaryDomain, secondaryDomain),
    networkTerminalDomain_(requireTerminalNetworkDomain(secondaryDomain)),
    mapper_
    (
        primaryDomain.mesh(),
        networkTerminalDomain_.terminalLocations(),
        dict.lookupOrDefault<scalar>("pvjRadius", 0.5e-3),
        dictionaryKeyCheck::getWord
        (
            dict,
            "pvjKernel",
            "uniform",
            pvjMapper::kernelTypes
        )
    ),
    pvjRadius_(dict.lookupOrDefault<scalar>("pvjRadius", 0.5e-3)),
    pvjDelay_(dict.lookupOrDefault<scalar>("pvjDelay", 0)),
    couplingMode_(parseCouplingMode(dict.get<word>("couplingMode"))),
    terminalCurrentBuffer_
    (
        networkTerminalDomain_.terminalNodes().size(),
        0.0
    ),
    terminalSourceBuffer_
    (
        networkTerminalDomain_.terminalNodes().size(),
        0.0
    ),
    lastObservedTissueActivation_
    (
        IOobject
        (
            // Named after the network entry that holds this coupling
            IOobject::groupName
            (
                "lastObservedTissueActivation",
                dict.parent().dictName()
            ),
            primaryDomain.mesh().time().timeName(),
            primaryDomain.mesh(),
            IOobject::READ_IF_PRESENT,
            IOobject::NO_WRITE
        ),
        0
    )
{
    if (pvjDelay_ < 0)
    {
        FatalIOErrorInFunction(dict)
            << "pvjDelay must be zero or positive (s); got " << pvjDelay_
            << exit(FatalIOError);
    }

    if (!purkinjeModelIO::readGlobalField(lastObservedTissueActivation_))
    {
        lastObservedTissueActivation_.setSize
        (
            networkTerminalDomain_.terminalNodes().size(),
            -1.0
        );
    }
}


void pvjCoupler::write()
{
    if (couplingMode_ == bidirectional && mesh_.time().outputTime())
    {
        purkinjeModelIO::writeGlobalField(lastObservedTissueActivation_);
    }
}


void pvjCoupler::clearTerminalCouplingBuffers() const
{
    terminalCurrentBuffer_ = 0.0;
    terminalSourceBuffer_ = 0.0;
}


void pvjCoupler::observeTerminalActivations()
{
    scalarField observedTissueTimes;
    scalarField latestTissueTimes;
    mapper_.gatherActivationTimes
    (
        primaryDomain_.activationTime(),
        lastObservedTissueActivation_,
        observedTissueTimes,
        latestTissueTimes
    );

    lastObservedTissueActivation_ = latestTissueTimes;
    networkTerminalDomain_.setTerminalActivationObservations(observedTissueTimes);
}

} // End namespace Foam

// ************************************************************************* //
