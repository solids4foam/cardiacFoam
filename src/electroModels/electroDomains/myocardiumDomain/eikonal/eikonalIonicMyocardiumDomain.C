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
#include "ionicModelIO.H"
#include "addToRunTimeSelectionTable.H"

namespace Foam
{

addNamedToRunTimeSelectionTable
(
    myocardiumDomainInterface,
    eikonalIonicMyocardiumDomain,
    dictionary,
    eikonalIonic
);


eikonalIonicMyocardiumDomain::eikonalIonicMyocardiumDomain
(
    const fvMesh& supportMesh,
    const word& model,
    const dictionary& myocardiumDict,
    const dictionary* cellModelPtr,
    const dictionary& conductionSystem,
    const scalar initialDeltaT,
    const bool externalPhiE
)
:
    eikonalMyocardiumDomain
    (
        supportMesh, model, myocardiumDict, cellModelPtr, conductionSystem,
        initialDeltaT, externalPhiE
    ),
    populationsPtr_
    (
        new ionicPopulations
        (
            supportMesh,
            *cellModelPtr,
            subsetCellMapPtr(),
            initialDeltaT,
            true
        )
    ),
    reaction_(populationsPtr_(), activationTime().primitiveField()),
    outFields_(),
    prePacingPtr_()
{
    ionicModelIO::allocateExportFields
    (
        populationsPtr_->model().exportedFieldNames(),
        mesh(),
        IOobject::NO_WRITE,
        outFields_
    );

    // Restored cells never enter the single-cell pacing loop.
    if (!readRestartState())
    {
        prePacingPtr_ =
            myocardiumPrePacing::New
            (
                supportMesh, mesh(), initialDeltaT, populationsPtr_(), nullptr
            );
    }
}


void eikonalIonicMyocardiumDomain::bindCellReaction
(
    activeTensionModel& tension, const dictionary& options,
    const scalarField& stretch, scalarField& ta, bool tensionLoaded
)
{
    reaction_.bind(tension, options, stretch, ta, tensionLoaded);
}


void eikonalIonicMyocardiumDomain::advance
(
    scalar t0,
    scalar dt,
    pimpleControl* pimplePtr
)
{
    eikonalMyocardiumDomain::advance(t0, dt, pimplePtr);
    reaction_.advance(t0, dt);
}


bool eikonalIonicMyocardiumDomain::readRestartState()
{
    // The activation was written with the cell states
    const bool loaded = reaction_.readRestartState(baseMesh());
    if (loaded)
    {
        activationRestored();
    }
    return loaded;
}


void eikonalIonicMyocardiumDomain::writeRestartState() const
{
    populationsPtr_->model().writeRestartState(baseMesh());
}


void eikonalIonicMyocardiumDomain::exportStates()
{
    if (!outFields_.empty())
    {
        reaction_.refreshIonicOutputs(time().value());
        populationsPtr_->model().exportStates(outFields_);
    }
}


void eikonalIonicMyocardiumDomain::write()
{
    eikonalMyocardiumDomain::write();
    forAll(outFields_, i)
    {
        writeField(outFields_[i]);
    }
}

} // End namespace Foam

// ************************************************************************* //
