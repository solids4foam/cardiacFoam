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

#include "eikonalIonicMyocardiumDomain.H"
#include "activeTensionModel.H"
#include "ionicModelIO.H"

namespace Foam
{

const word eikonalIonicMyocardiumDomain::modelName("eikonalIonic");


eikonalIonicMyocardiumDomain::eikonalIonicMyocardiumDomain
(
    const fvMesh& supportMesh,
    const dictionary& myocardiumDict,
    const dictionary& conductionSystem,
    autoPtr<ionicModel>&& ionic
)
:
    eikonalMyocardiumDomain(supportMesh, myocardiumDict, conductionSystem),
    ionicModelPtr_(std::move(ionic)),
    reactionBlocks_(),
    ionicLoaded_(false),
    tension_(nullptr),
    stretch_(nullptr),
    activeStress_(nullptr),
    outFields_()
{
    const wordList exportedNames = ionicModelPtr_->exportedFieldNames();
    outFields_.setSize(exportedNames.size());
    forAll(exportedNames, i)
    {
        outFields_.set
        (
            i,
            new volScalarField
            (
                IOobject
                (
                    ionicModelIO::exportFieldName(exportedNames[i]),
                    mesh().time().timeName(),
                    mesh(),
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                mesh(),
                dimless,
                "zeroGradient"
            )
        );
    }
}


void eikonalIonicMyocardiumDomain::bindCellReaction
(
    activeTensionModel& tension, const dictionary& options,
    const scalarField& stretch, scalarField& ta, bool tensionLoaded
)
{
    cellModelAssembly::mountReaction
    (
        ionicModelPtr_(), tension, options, reactionBlocks_, true
    );
    cellModelAssembly::checkRestart(ionicLoaded_, tensionLoaded);
    tension_ = &tension;
    stretch_ = &stretch;
    activeStress_ = &ta;
}


void eikonalIonicMyocardiumDomain::advance
(
    scalar t0,
    scalar dt,
    pimpleControl* pimplePtr
)
{
    eikonalMyocardiumDomain::advance(t0, dt, pimplePtr);
    advanceCellReaction(t0, dt);
}


void eikonalIonicMyocardiumDomain::advanceCellReaction(scalar t0, scalar dt)
{
    if (!tension_)
    {
        FatalErrorInFunction
            << "myocardiumModel " << modelName << " advances its ionic cells "
            << "with an active tension model: run it in an electromechanics "
            << "case with activeTensionSignal electro." << exit(FatalError);
    }

    cellModelAssembly::advanceActivatedReaction
    (
        reactionBlocks_, *tension_, t0, dt, activationTime().primitiveField(),
        *stretch_, *activeStress_, time().writeTime()
    );
}


bool eikonalIonicMyocardiumDomain::readRestartState()
{
    ionicLoaded_ = ionicModelPtr_->readRestartState(baseMesh());
    return ionicLoaded_;
}


void eikonalIonicMyocardiumDomain::writeRestartState() const
{
    ionicModelPtr_->writeRestartState(baseMesh());
}


void eikonalIonicMyocardiumDomain::exportStates()
{
    if (!outFields_.empty())
    {
        ionicModelPtr_->exportStates(outFields_);
    }
}


void eikonalIonicMyocardiumDomain::write()
{
    eikonalMyocardiumDomain::write();
    exportStates();
    forAll(outFields_, i)
    {
        outFields_[i].write();
    }
}

} // End namespace Foam

// ************************************************************************* //
