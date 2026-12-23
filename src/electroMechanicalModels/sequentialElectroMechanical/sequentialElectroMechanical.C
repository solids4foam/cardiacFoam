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

#include "sequentialElectroMechanical.H"
#include "addToRunTimeSelectionTable.H"
#include "fibreStretch.H"
#include "dictionaryKeyCheck.H"
#include "restartStateIO.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

namespace electroMechanicalModels
{

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

defineTypeNameAndDebug(sequentialElectroMechanical, 0);
addToRunTimeSelectionTable
(
    electroMechanicalModel, sequentialElectroMechanical, dictionary
);


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

sequentialElectroMechanical::sequentialElectroMechanical
(
    Time& runTime,
    const word& region
)
:
    electroMechanicalModel
    (
        typeName,
        runTime,
        region
    ),
    Ta_
    (
        IOobject
        (
            "Ta",
            runTime.timeName(),
            solid().mesh(),
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        solid().mesh(),
        dimensionedScalar("zero", dimPressure, 0.0),
        "zeroGradient"
    ),
    TaScale_
    (
        electroMechanicalProperties().lookupOrDefault<scalar>("TaScale", 1e3)
    ),
    electroTa_(electro().mesh().nCells(), 0.0),
    lambdaField_(electro().mesh().nCells(), 1.0),
    activeTensionModel_
    (
        activeTensionModel::New
        (
            activeTensionProperties(),
            electro().mesh().nCells()
        )
    ),
    verificationModelPtr_(),
    templateProviderPtr_()
{
    const ElectromechanicalSignalProvider* prov = electro().provider();

    const dictionary& dict = electroMechanicalProperties();
    const word signal = dictionaryKeyCheck::getWord
    (
        dict, "activeTensionSignal", "electro",
        wordList({"electro", "templates"})
    );
    if (signal != "electro" && electro().needsActiveTension())
    {
        FatalIOErrorInFunction(dict)
            << "The myocardium cells advance only in one cell system with"
            << " the active tension model: activeTensionSignal electro"
            << exit(FatalIOError);
    }
    if (signal == "templates")
    {
        templateProviderPtr_.reset
        (
            new templateSignalProvider
            (
                electro().mesh(),
                electroMechanicalProperties().subDict("activeTensionTemplates"),
                electro().dictionaries().heterogeneityDict()
            )
        );
        prov = templateProviderPtr_.get();
    }

    if (prov)
    {
        activeTensionModel_->setElectromechanicalSignalProvider(*prov);
    }

    activeTensionModel_->validateProvider();

    if (!solid().mesh().foundObject<volVectorField>("f0"))
    {
        IOobject f0Header
        (
            "f0",
            runTime.timeName(),
            solid().mesh(),
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        );

        if (!f0Header.typeHeaderOk<volVectorField>(true))
        {
            f0Header.instance() = "0";
        }

        new volVectorField(f0Header, solid().mesh());

        Info<< "    Registered f0 in solid objectRegistry, read from time "
            << f0Header.instance().c_str() << "." << nl << endl;
    }

    const bool activeTensionRestarted =
        activeTensionModel_->readRestartState(electro().mesh());

    // Older runs wrote the tension states in the solid region
    const fileName oldState
    (
        restartStateIO::path
        (
            solid().mesh(), activeTensionModel_->type() + "State"
        )
    );
    if (!activeTensionRestarted && isFile(oldState))
    {
        FatalErrorInFunction
            << "The active tension states are read from the region "
            << electro().mesh().name() << ". Move " << oldState << " to "
            << restartStateIO::path(electro().mesh(), oldState.name())
            << exit(FatalError);
    }

    if (activeTensionRestarted)
    {
        updateLambda();
        activeTensionModel_->refreshRestartState
        (
            electro().mesh(), lambdaField_
        );
        if (activeTensionModel_->restartTension(electroTa_))
        {
            updateTa();
        }
    }

    if (!activeTensionRestarted)
    {
        electro().prePace
        (
            prov && signal == "electro" ? activeTensionModel_.get() : nullptr,
            dict
        );
    }

    if
    (
        electromechanicalVerificationModel::configured
        (
            electroMechanicalProperties()
        )
    )
    {
        verificationModelPtr_ =
            electromechanicalVerificationModel::New
            (
                electroMechanicalProperties(),
                activeTensionProperties()
            );
    }

    if (verificationModelPtr_.valid())
    {
        verificationModelPtr_->initialize
        (
            electro().VmRef(),
            solid().D()
        );
    }

    if (signal == "electro" && !(verificationModelPtr_ && !activeTensionModel_->cellOde()))
    {
        electro().bindCellReaction
        (
            activeTensionModel_(), dict, lambdaField_, electroTa_,
            activeTensionRestarted
        );
        sharedReaction_ = true;
    }
    if
    (
        !sharedReaction_
     && activeTensionModel_->selectedExchanges()
    )
        FatalIOErrorInFunction(activeTensionModel_->dict())
            << "troponinFeedback requires the ionic and tension models"
            << " in one cell system (activeTensionSignal electro)"
            << exit(FatalIOError);

    Info<< "    Active tension model: "
        << activeTensionModel_->type() << nl
        << "    TaScale (model units -> Pa): " << TaScale_ << nl
        << "    Integration points: " << electro().mesh().nCells() << nl
        << endl;
}


void sequentialElectroMechanical::writeFields(const Time& runTime)
{
    electroMechanicalModel::writeFields(runTime);
    activeTensionModel_->writeRestartState(electro().mesh());
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void sequentialElectroMechanical::updateTa()
{
    scalarField& TaI = Ta_.primitiveFieldRef();

    mapping().electroToSolid(electroTa_, TaI);

    if (TaScale_ != 1.0)
    {
        TaI *= TaScale_;
    }

    Ta_.correctBoundaryConditions();
}


void sequentialElectroMechanical::updateLambda()
{
    const fvMesh& solidMesh = solid().mesh();

    const volVectorField& D  = solidMesh.lookupObject<volVectorField>("D");
    const volVectorField& f0 = solidMesh.lookupObject<volVectorField>("f0");

    scalarField solidLambda(solidMesh.nCells());
    fibreStretch(D, f0, solidLambda);
    mapping().solidToElectro(solidLambda, lambdaField_);
}


bool sequentialElectroMechanical::evolve()
{
    Info<< "Evolving " << type() << endl;

    if (verificationModelPtr_.valid())
    {
        verificationModelPtr_->preSolve
        (
            electro().VmRef(),
            solid().D()
        );
    }

    updateLambda();
    electro().evolve();

    const scalar t  = runTime().value();
    const scalar dt = runTime().deltaT().value();

    if (templateProviderPtr_ || (verificationModelPtr_ && !sharedReaction_))
    {
        activeTensionModel_->calculateTension(t, dt, lambdaField_, electroTa_);
    }

    updateTa();

    solid().evolve();
    solid().updateTotalFields();

    if
    (
        verificationModelPtr_.valid()
     && verificationModelPtr_->shouldPostProcess(electro().Vm(), solid().D())
    )
    {
        verificationModelPtr_->postProcess(electro().Vm(), solid().D(), Ta_);
    }

    return true;
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace electroMechanicalModels

} // End namespace Foam

// ************************************************************************* //
