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

Class
    singleCellSolver

Description
    Single-cell electrophysiology solver based on OpenFOAM.

Author
    Simao Nieto de Castro. All rights reserved.
    Philip Cardiff, UCD. All rights reserved.

SourceFiles
    singleCellSolver.C
\*---------------------------------------------------------------------------*/

#ifndef singleCellSolver_H
#define singleCellSolver_H

#include "electroModel.H"
#include "ionicModel.H"
#include "activeTensionModel.H"
#include "electroVerificationModel.H"
#include "scalarField.H"
#include "overrideTypeName.H"
#include "cellReaction.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace electroModels
{

/*---------------------------------------------------------------------------*\
                        Class singleCellSolver Declaration
\*---------------------------------------------------------------------------*/

class singleCellSolver
:
    public electroModel
{
    //- The run-time selected ionic model, one population of one point
    ionicPopulations populations_;

    //- Optional ionic-model pre/post processor selected from the ionic model
    //  type
    autoPtr<electroVerificationModel> verificationModelPtr_;

    //- Run-time selectable active tension model
    autoPtr<activeTensionModel> activeTensionModelPtr_;

    cellReaction reaction_;

    //- Output file pointer for active tension
    autoPtr<OFstream> outputTaPtr_;

    //- Fibre stretch for active tension
    scalarField lambdaField_;

    //- Active tension output values
    scalarField TaField_;

    //- Processor-declared fields used for pre-processing data exchange
    wordList preProcessFieldNames_;
    PtrList<volScalarField> preProcessFields_;

    //- Processor-declared scratch fields used only for post-processing
    wordList postProcessFieldNames_;
    PtrList<volScalarField> postProcessFields_;

    //- Output file pointer
    autoPtr<OFstream> outputPtr_;

    //- Transmembrane voltage field
    volScalarField Vm_;

    //- Ionic model output fields used by lifecycle hooks
    PtrList<volScalarField> outFields_;

    //- Reused scratch field for the ionic current output channel
    scalarField dummyIonicCurrentField_;

    //- Disallow default bitwise copy construct
    singleCellSolver(const singleCellSolver&);

    //- Disallow default bitwise assignment
    void operator=(const singleCellSolver&);

    //- Vm (V) from the cell's state: the cell integrates Vm itself
    void updateVmFromState();


public:

    //- Runtime type information
    OverrideTypeName("singleCellSolver");

    // Constructors

        //- Construct as selected by electroModel::New
        singleCellSolver
        (
            const word& modelType,
            Time& runTime,
            const word& region = dynamicFvMesh::defaultRegion
        );

    //- Destructor
    virtual ~singleCellSolver() {}

    // Member Functions

        //- singleCellSolver is ODE-only; deltaT is driven by controlDict.
        //  Override to prevent the base class from dereferencing the empty
        //  domainSystem_.
        virtual void setDeltaT(Time& runTime) override
        {
            physicsModel::setDeltaT(runTime);
        }

        //- Evolve the electro model
        virtual bool evolve() override;

        //- Write the ionic restart state
        virtual void writeRestartState() const override;

        //- This function is called at the end of the simulation
        virtual void end() override;

        //- Return transmembrane voltage (needed by composite models)
        virtual const volScalarField& Vm() const override
        {
            return Vm_;
        }

        virtual volScalarField& VmRef() override
        {
            return Vm_;
        }

        //- Return optional coupling signal provider (e.g. ionic model)
        virtual const ElectromechanicalSignalProvider* provider() const override
        {
            return &populations_.model();
        }
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace electroModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
