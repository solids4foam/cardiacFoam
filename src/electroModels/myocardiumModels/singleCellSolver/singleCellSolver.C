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

#include "singleCellSolver.H"
#include "addToRunTimeSelectionTable.H"
#include "dimVoltage.H"
#include "stimulusIO.H"
#include "ionicModelIO.H"
#include "OSspecific.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace electroModels
{

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

defineTypeNameWithName(singleCellSolver, "singleCellSolver");
defineDebugSwitch(singleCellSolver, 0);
addNamedToRunTimeSelectionTable
(
    electroModel,
    singleCellSolver,
    dictionary,
    singleCell
);


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

singleCellSolver::singleCellSolver
(
    const word& modelType,
    Time& runTime,
    const word& region
)
:
    electroModel(modelType, runTime, region),
    populations_
    (
        dictionaries().cellModel(),
        1,
        runTime.deltaTValue(),
        true
    ),
    verificationModelPtr_
    (
        electroVerificationModel::New
        (
            dictionaries().cellModel()
        )
    ),
    activeTensionModelPtr_(),
    reaction_(populations_),
    outputTaPtr_(),
    lambdaField_(1, 1.0),
    TaField_(1, 0.0),
    preProcessFieldNames_
    (
        verificationModelPtr_
            ? verificationModelPtr_->preProcessFieldNames(populations_.model())
            : wordList()
    ),
    preProcessFields_(),
    postProcessFieldNames_
    (
        verificationModelPtr_
            ? verificationModelPtr_
                ->requiredPostProcessFieldNames(populations_.model())
            : wordList()
    ),
    postProcessFields_(),
    outputPtr_(),
    Vm_
    (
        IOobject
        (
            "Vm",
            runTime.timeName(),
            mesh(),
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        mesh(),
        dimensionedScalar(dimVoltage, Zero),
        "zeroGradient"
    ),
    outFields_(),
    dummyIonicCurrentField_(1, 0.0)
{
    reaction_.readRestartState(mesh());
    if (const dictionary* activeTensionPtr = dictionaries().activeTensionPtr())
    {
        activeTensionModelPtr_ = activeTensionModel::New
        (
            *activeTensionPtr,
            1
        );
        activeTensionModelPtr_->setElectromechanicalSignalProvider
        (
            populations_.model()
        );
        activeTensionModelPtr_->validateProvider();
        reaction_.bind
        (
            activeTensionModelPtr_(), dictionaries().root(), lambdaField_,
            TaField_, activeTensionModelPtr_->readRestartState(mesh())
        );
    }
    updateVmFromState();

    const fileName outputDir(runTime.path() / "postProcessing");
    mkDir(outputDir);

    const word outputSuffix =
        ionicModelIO::constantOverrideOutputSuffix(dictionaries().ionic());

    word outputName =
        populations_.model().type()
      + "_"
      + populations_.model().tissueName()
      + "_"
      + stimulusIO::protocolSuffix(dictionaries().root());

    if (!outputSuffix.empty())
    {
        outputName += "_";
        outputName += outputSuffix;
    }

    const fileName outFile
    (
        outputDir
      / (outputName + ".txt")
    );

    outputPtr_.reset(new OFstream(outFile));
    OFstream& output = outputPtr_.ref();

    output.setf(std::ios::fixed);
    output.precision(7);

    const wordList exportNames = populations_.model().exportedFieldNames();

    if (!exportNames.empty())
    {
        Info<< "Exporting fields: " << exportNames << nl;
    }

    outFields_.setSize(exportNames.size());
    forAll(exportNames, i)
    {
        outFields_.set
        (
            i,
            new volScalarField
            (
                IOobject
                (
                    ionicModelIO::exportFieldName(exportNames[i]),
                    runTime.timeName(),
                    mesh(),
                    IOobject::NO_READ,
                    IOobject::AUTO_WRITE
                ),
                mesh(),
                dimless,
                "zeroGradient"
            )
        );

        if (outFields_[i].name() != exportNames[i])
        {
            Info<< "Export " << exportNames[i] << " written as "
                << outFields_[i].name() << nl;
        }
    }

    if (verificationModelPtr_)
    {
        electroVerificationModel::allocateFields
        (
            preProcessFieldNames_,
            mesh(),
            "preProcess_",
            preProcessFields_
        );

        electroVerificationModel::allocateFields
        (
            postProcessFieldNames_,
            mesh(),
            "postProcess_",
            postProcessFields_
        );

        verificationModelPtr_->preProcess
        (
            populations_.model(), Vm_, preProcessFields_
        );
    }
    populations_.model().writeHeader(output);

    if (activeTensionModelPtr_)
    {
        const fileName outFileTa
        (
            outputDir
          / (outputName + "_Ta.txt")
        );
        outputTaPtr_.reset(new OFstream(outFileTa));
        outputTaPtr_->setf(std::ios::fixed);
        outputTaPtr_->precision(7);

        activeTensionModelPtr_->writeHeader(outputTaPtr_.ref());
    }
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void singleCellSolver::updateVmFromState()
{
    if
    (
        populations_.model().verificationFamily().empty()
     && populations_.model().VmFromState(Vm_.primitiveFieldRef())
    )
    {
        Vm_.correctBoundaryConditions();
    }
}


bool singleCellSolver::evolve()
{
    const scalar t0 = runTime().value() - runTime().deltaTValue();
    const scalar dt = runTime().deltaTValue();
    const scalar t1 = runTime().value();

    dummyIonicCurrentField_ = 0.0;
    reaction_.advance(t0, dt, Vm_.primitiveField(), dummyIonicCurrentField_);

    updateVmFromState();

    const bool shouldPostProcess =
        verificationModelPtr_
      ? verificationModelPtr_->shouldPostProcess(populations_.model(), Vm_)
      : false;

    if ((runTime().outputTime() || shouldPostProcess) && !outFields_.empty())
    {
        populations_.model().exportStates(outFields_);
    }

    if (shouldPostProcess && verificationModelPtr_)
    {
        if (!postProcessFields_.empty())
        {
            populations_.model().exportFields
            (
                postProcessFieldNames_,
                postProcessFields_
            );
        }

        verificationModelPtr_->postProcess
        (
            populations_.model(),
            Vm_,
            postProcessFields_
        );
    }

    if
    (
        ionicModelIO::shouldWriteStep
        (
            t0, t1, dictionaries().root(), false
        )
    )
    {
        populations_.model().write(runTime().value(), outputPtr_.ref());
        if (activeTensionModelPtr_)
        {
            activeTensionModelPtr_->write(runTime().value(), outputTaPtr_.ref());
        }
    }

    return true;
}


void singleCellSolver::writeRestartState() const
{
    populations_.model().writeRestartState(mesh());
    if (activeTensionModelPtr_) activeTensionModelPtr_->writeRestartState(mesh());
}


void singleCellSolver::end()
{
    runTime().printExecutionTime(Info);

    Info<< "Results written to: " << outputPtr_->name() << nl
        << "Format: [Time STATES ALGEBRAIC RATES]" << endl;

    if (activeTensionModelPtr_)
    {
        Info<< "Active tension results written to: " << outputTaPtr_->name() << endl;
    }
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace electroModels
} // End namespace Foam

// ************************************************************************* //
