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

#include "eikonalMonodomainPvjCoupler.H"
#include "restitutionTemplates.H"
#include "purkinjeModelIO.H"
#include "dictionaryKeyCheck.H"
#include "addToRunTimeSelectionTable.H"

namespace Foam
{

defineTypeNameAndDebug(eikonalMonodomainPvjCoupler, 0);
addToRunTimeSelectionTable
(
    electroDomainCoupler,
    eikonalMonodomainPvjCoupler,
    dictionary
);


eikonalMonodomainPvjCoupler::eikonalMonodomainPvjCoupler
(
    tissueCouplingEndpoint& primaryDomain,
    electroDomainInterface& secondaryDomain,
    const dictionary& dict
)
:
    pvjCoupler(primaryDomain, secondaryDomain, dict),
    terminalActivationBuffer_(),
    R_pvj_(),
    implicitCoupling_
    (
        dictionaryKeyCheck::getWord
        (
            dict,
            "pvjCouplingScheme",
            "explicit",
            wordList({"explicit", "implicit"})
        ) == "implicit"
    ),
    vmTemplateOffset_
    (
        IOobject
        (
            // Named after the network entry that holds this coupling
            IOobject::groupName("vmTemplateOffset", dict.parent().dictName()),
            primaryDomain.mesh().time().timeName(),
            primaryDomain.mesh(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        0
    )
{
    if (dict.found("seedProfile"))
    {
        FatalIOErrorInFunction(dict)
            << "seedProfile is used only by eikonalPvjCoupler. Remove it."
            << exit(FatalIOError);
    }

    if (dict.found("rPvj"))
    {
        R_pvj_ = scalarField(networkTerminalDomain_.terminalNodes().size(), dict.get<scalar>("rPvj"));
    }
    else
    {
        FatalErrorInFunction
            << "Missing rPvj in the coupling dictionary for "
            << "eikonalMonodomainPvjCoupler" << exit(FatalError);
    }

    if (!primaryDomain.ionicModelPtr())
    {
        FatalErrorInFunction
            << "eikonalMonodomainPvjCoupler requires a tissue domain with an "
            << "ionic model" << exit(FatalError);
    }

    const label nTerminals = R_pvj_.size();

    if (purkinjeModelIO::readGlobalField(vmTemplateOffset_))
    {
        if (vmTemplateOffset_.size() == 1)
        {
            const scalar offset = vmTemplateOffset_[0];
            vmTemplateOffset_.setSize(nTerminals);
            vmTemplateOffset_ = offset;
        }
        else if (vmTemplateOffset_.size() != nTerminals)
        {
            FatalErrorInFunction
                << vmTemplateOffset_.objectPath() << " has "
                << vmTemplateOffset_.size() << " values for "
                << nTerminals << " junctions" << exit(FatalError);
        }
    }
    else if (mesh_.time().startTimeIndex() > 0)
    {
        FatalErrorInFunction
            << "Incomplete restart. Missing " << vmTemplateOffset_.name()
            << " at time " << mesh_.time().timeName()
            << ": the tissue may no longer be at rest, so the resting "
            << "potential at the junctions cannot be taken from it. Restore "
            << "the file from the run that wrote this time."
            << exit(FatalError);
    }
}


void eikonalMonodomainPvjCoupler::write()
{
    pvjCoupler::write();

    if (mesh_.time().outputTime())
    {
        purkinjeModelIO::writeGlobalField(vmTemplateOffset_);
    }
}


void eikonalMonodomainPvjCoupler::prepareSecondaryCoupling(scalar t0, scalar dt)
{
    (void)t0;
    (void)dt;

    if (couplingMode_ == bidirectional)
    {
        observeTerminalActivations();
    }

    clearTerminalCouplingBuffers();

    networkTerminalDomain_.setTerminalCoupling
    (
        terminalCurrentBuffer_,
        terminalSourceBuffer_
    );
}


void eikonalMonodomainPvjCoupler::preparePrimaryCoupling(scalar t0, scalar dt)
{
    (void)t0;
    (void)dt;

    networkTerminalDomain_.terminalActivationTime(terminalActivationBuffer_);

    const label nTerminalNodes = networkTerminalDomain_.terminalNodes().size();

    scalarField tissueVoltage;
    mapper_.gatherVm3DPvjs(primaryDomain_.Vm(), tissueVoltage);

    // First step of a cold start: the tissue is at rest, after any pre-pacing
    if (vmTemplateOffset_.empty())
    {
        vmTemplateOffset_ =
            tissueVoltage - restitutionTemplates::purkinjeVmValues[0]*1e-3;
    }

    scalarField terminalVoltage
    (
        vmTemplateOffset_ + restitutionTemplates::purkinjeVmValues[0]*1e-3
    );
    const scalar currentTime = mesh_.time().value();

    for (label i = 0; i < nTerminalNodes; ++i)
    {
        const scalar tact = terminalActivationBuffer_[i] + pvjDelay_;

        if (currentTime >= tact)
        {
            const scalar localTime = currentTime - tact;
            terminalVoltage[i] =
                restitutionTemplates::evaluatePurkinjeVmTemplate(localTime)*1e-3
              + vmTemplateOffset_[i];
        }
    }

    const scalarField* specificR_pvj = networkTerminalDomain_.terminalResistances();
    if (specificR_pvj)
    {
        R_pvj_ = *specificR_pvj;
    }

    for (label i = 0; i < nTerminalNodes; ++i)
    {
        terminalCurrentBuffer_[i] = (terminalVoltage[i] - tissueVoltage[i]) / R_pvj_[i];
    }

    if (implicitCoupling_)
    {
        mapper_.depositImplicitCoupling
        (
            terminalVoltage,
            R_pvj_,
            primaryDomain_.sourceField(),
            *primaryDomain_.implicitSourceCoeffPtr()
        );
    }
    else
    {
        mapper_.depositCoupling
        (
            terminalCurrentBuffer_,
            primaryDomain_.sourceField()
        );
    }

    mapper_.volumetricSource
    (
        terminalCurrentBuffer_,
        terminalSourceBuffer_
    );

    networkTerminalDomain_.setTerminalCoupling
    (
        terminalCurrentBuffer_,
        terminalSourceBuffer_
    );
}

} // End namespace Foam

// ************************************************************************* //
