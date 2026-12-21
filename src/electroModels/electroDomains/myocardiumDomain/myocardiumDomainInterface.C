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

#include "myocardiumDomainInterface.H"
#include "myocardiumDomain.H"
#include "eikonalMyocardiumDomain.H"
#include "eikonalIonicMyocardiumDomain.H"
#include "electroVerificationModel.H"
#include "error.H"
#include "volFields.H"
#include "prePacingIO.H"

namespace Foam
{

namespace
{

//- Single-cell pre-pacing of the myocardium populations when
//  prePacingProperties enables it. Vm, when given, is seeded too.
autoPtr<myocardiumPrePacing> newPrePacing
(
    const fvMesh& mesh,
    const fvMesh& myocardiumMesh,
    const scalar initialDeltaT,
    const ionicPopulations& populations,
    volScalarField* VmPtr
)
{
    if (!prePacingIO::configFor(mesh, word::null).enabled)
    {
        return nullptr;
    }

    return autoPtr<myocardiumPrePacing>
    (
        new myocardiumPrePacing
        (
            myocardiumMesh, initialDeltaT, populations, VmPtr
        )
    );
}

} // End anonymous namespace


autoPtr<myocardiumDomainInterface> myocardiumDomainInterface::New
(
    const fvMesh& mesh,
    const word& model,
    const dictionary& myocardium,
    const dictionary* cellModelPtr,
    const dictionary& conductionSystem,
    scalar initialDeltaT,
    const bool externalPhiE
)
{
    if (model == eikonalMyocardiumDomain::modelName)
    {
        return autoPtr<myocardiumDomainInterface>
        (
            new eikonalMyocardiumDomain(mesh, myocardium, conductionSystem)
        );
    }

    // ionicProperties with the entries of myocardiumProperties
    const dictionary& cellModel = *cellModelPtr;

    if (model == eikonalIonicMyocardiumDomain::modelName)
    {
        // Each myocardium cell integrates its own voltage
        autoPtr<ionicPopulations> populationsPtr
        (
            new ionicPopulations
            (
                mesh,
                cellModel,
                myocardiumDomain::configuredCellCount(mesh, myocardium),
                initialDeltaT,
                true
            )
        );
        const ionicPopulations& populations = populationsPtr();

        autoPtr<eikonalIonicMyocardiumDomain> eikonalPtr
        (
            new eikonalIonicMyocardiumDomain
            (
                mesh, myocardium, conductionSystem, std::move(populationsPtr)
            )
        );

        // Restored cells never enter the single-cell pacing loop.
        if (!eikonalPtr->readRestartState())
        {
            static_cast<myocardiumDomainInterface&>(eikonalPtr()).prePacingPtr_ =
                newPrePacing
                (
                    mesh, eikonalPtr->mesh(), initialDeltaT, populations, nullptr
                );
        }

        return autoPtr<myocardiumDomainInterface>(eikonalPtr.ptr());
    }

    const bool composite = cellModel.found("ionicModels");
    const label nCells =
        myocardiumDomain::configuredCellCount(mesh, myocardium);

    autoPtr<ionicPopulations> populationsPtr
    (
        new ionicPopulations(mesh, cellModel, nCells, initialDeltaT, false)
    );
    const ionicPopulations& populations = populationsPtr();

    autoPtr<electroVerificationModel> verificationModelPtr =
        electroVerificationModel::New(cellModel);

    if (composite && verificationModelPtr)
    {
        FatalErrorInFunction
            << "A verification model is not available with ionicModels."
            << exit(FatalError);
    }

    autoPtr<myocardiumDomain> tissuePtr
    (
        myocardiumDomain::New
        (
            mesh,
            model + "Solver",
            myocardium,
            std::move(populationsPtr),
            std::move(verificationModelPtr),
            externalPhiE
        )
    );

    // Restored tissue never enters the single-cell pacing loop.
    if (!tissuePtr->readRestartState())
    {
        volScalarField& Vm = tissuePtr->VmRef();

        static_cast<myocardiumDomainInterface&>(tissuePtr()).prePacingPtr_ =
            newPrePacing(mesh, Vm.mesh(), initialDeltaT, populations, &Vm);
    }

    return autoPtr<myocardiumDomainInterface>(tissuePtr.ptr());
}

} // End namespace Foam

// ************************************************************************* //
