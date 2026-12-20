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

#include "electroModel.H"
#include "myocardiumPrePacing.H"
#include "addToRunTimeSelectionTable.H"
#include "dimVoltage.H"
#include "electrophysicsSystemBuilder.H"


// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    const dimensionSet dimVoltage(dimMass*dimArea/(pow3(dimTime)*dimCurrent));

    defineTypeNameAndDebug(electroModel, 0);
    defineRunTimeSelectionTable(electroModel, dictionary);
    addToRunTimeSelectionTable(physicsModel, electroModel, physicsModel);

}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void Foam::electroModel::makePimpleControl() const
{
    if (pimplePtr_)
    {
        FatalErrorIn("void Foam::electroModel::makePimpleControl() const")
            << "pointer already set" << abort(FatalError);
    }

    pimplePtr_.reset
    (
        new pimpleControl
        (
            const_cast<fvMesh&>
            (
                refCast<const fvMesh>(mesh())
            )
        )
    );
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::electroModel::electroModel
(
    const word& type,
    Time& runTime,
    const word& region
)
:
    physicsModel(type, runTime),
    // electroProperties and the files it declares, in constant/[region/]
    dictionaries_(runTime, region),
    meshPtr_
    (
        dynamicFvMesh::New
        (
            IOobject
            (
                region,
                runTime.timeName(),
                runTime,
                IOobject::MUST_READ
            )
        )
    ),
    pimplePtr_(),
    advanceTimings_(),
    evolved_(false),
    domainSystem_()
{}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::electroModel::~electroModel()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //


Foam::autoPtr<Foam::electroModel> Foam::electroModel::New
(
    Time& runTime,
    const word& region,
    bool deferPrePacing
)
{
    // Pre-read the electroModel of electroProperties alone
    const word modelType
    (
        electroDictionaries::readElectroModel(runTime, region)
    );

    auto* ctorPtr = dictionaryConstructorTable(modelType);

    if (ctorPtr)
    {
        autoPtr<electroModel> model(ctorPtr(modelType, runTime, region));
        if (!deferPrePacing)
        {
            if (model->needsActiveTension())
            {
                FatalErrorInFunction
                    << "The myocardium cells advance only with an active "
                    << "tension model: run them in an electromechanical model "
                    << "with activeTensionSignal electro." << exit(FatalError);
            }
            model->prePace(nullptr, dictionary::null);
        }
        return model;
    }

    if (!dictionaryConstructorTablePtr_)
    {
        FatalErrorInFunction
            << "No electroModel implementations are registered in the "
            << "runtime table while selecting electroModel '"
            << modelType << "'."
            << exit(FatalError);
    }

    FatalErrorInLookup
    (
        "electroModel",
        modelType,
        *dictionaryConstructorTablePtr_
    ) << exit(FatalError);

    return autoPtr<electroModel>();
}


void Foam::electroModel::prePace(activeTensionModel* tension, const dictionary& options)
{
    if (!domainSystem_.hasMyocardium()) return;
    const fvMesh& mesh =
        static_cast<const electroStateProvider&>
        (
            domainSystem_.myocardium()
        ).mesh();
    const word& name = myocardiumPrePacing::typeName;
    if (mesh.foundObject<myocardiumPrePacing>(name))
    {
        mesh.lookupObjectRef<myocardiumPrePacing>(name).pace(tension, options);
    }
}


Foam::pimpleControl& Foam::electroModel::pimple()
{
    if (!pimplePtr_)
    {
        makePimpleControl();
    }

    return pimplePtr_();
}


void Foam::electroModel::writeFields(const Time& runTime)
{
    physicsModel::writeFields(runTime);
    writeElectroOutput();
}


void Foam::electroModel::writeElectroOutput()
{
    if (domainSystem_.hasMyocardium())
    {
        domainSystem_.myocardium().write();
    }

    domainSystem_.writePotentialDomain();
    writeRestartState();
}


void Foam::electroModel::configureECGDomains()
{
    const electroStateProvider* potentialStateProviderPtr =
        domainSystem_.hasPotentialDomain()
      ? &domainSystem_.potentialStateProvider()
      : nullptr;

    electrophysicsSystemBuilder::configureECGDomains
    (
        domainSystem_,
        domainSystem_.myocardium(),
        potentialStateProviderPtr,
        dictionaries_
    );
}


void Foam::electroModel::setDeltaT(Time& runTime)
{
    if (domainSystem_.hasMyocardium())
        domainSystem_.myocardium().applyModelTimeControls(runTime);

    physicsModel::setDeltaT(runTime);
}


bool Foam::electroModel::evolve()
{
    if (evolved_ && solvedOnce())
    {
        return true;
    }
    evolved_ = true;

    const scalar dt = runTime().deltaTValue();
    const scalar t0 = runTime().value() - dt;

    const bool converged =
        domainSystem_.advance(t0, dt, &pimple(), advanceTimings_);

    if (domainSystem_.hasMyocardium())
    {
        if (domainSystem_.myocardium().shouldPostProcess())
        {
            domainSystem_.myocardium().postProcess();
        }
        else if (runTime().outputTime())
        {
            domainSystem_.myocardium().exportStates();
        }
    }

    domainSystem_.writeConductionCouplings();
    domainSystem_.writeConductionDomains();
    domainSystem_.writeECGDomains();

    return converged;
}


void Foam::electroModel::end()
{
    domainSystem_.endECGDomains();
    domainSystem_.endConductionCouplings();
    domainSystem_.endConductionDomains();

    dictionaries_.write();
}
// ************************************************************************* //
