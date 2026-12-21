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
    eikonalIonicMyocardiumDomain

Description
    Eikonal myocardium whose cells each integrate an ionic model, with its
    own voltage, excited at the cell's activation time. The activation is
    solved once; the cells advance at every step in one system with the
    bound active tension model (bindCellReaction).

SourceFiles
    eikonalIonicMyocardiumDomain.C
\*---------------------------------------------------------------------------*/

#ifndef eikonalIonicMyocardiumDomain_H
#define eikonalIonicMyocardiumDomain_H

#include "eikonalMyocardiumDomain.H"
#include "cellReaction.H"
#include "ionicPopulations.H"
#include "myocardiumPrePacing.H"

namespace Foam
{

class eikonalIonicMyocardiumDomain
:
    public eikonalMyocardiumDomain
{
    autoPtr<ionicPopulations> populationsPtr_;
    cellReaction reaction_;
    PtrList<volScalarField> outFields_;

    //- Single-cell pre-pacing; null unless constant/prePacingProperties
    //  enables it for a fresh start
    autoPtr<myocardiumPrePacing> prePacingPtr_;

public:

    using eikonalMyocardiumDomain::advance;

    //- Construct from myocardiumProperties and conductionSystemProperties,
    //  with ionic populations of the cell model that integrate their own
    //  voltage, one point per myocardium cell
    eikonalIonicMyocardiumDomain
    (
        const fvMesh& supportMesh,
        const word& model,
        const dictionary& myocardiumDict,
        const dictionary* cellModelPtr,
        const dictionary& conductionSystem,
        const scalar initialDeltaT,
        const bool externalPhiE
    );

    virtual ~eikonalIonicMyocardiumDomain() = default;

    virtual ionicModel* ionicModelPtr() override
    {
        return &populationsPtr_->model();
    }

    virtual const ElectromechanicalSignalProvider* provider() const override
    {
        return &populationsPtr_->model();
    }

    virtual bool needsActiveTension() const override
    {
        return true;
    }

    virtual bool solvedOnce() const override
    {
        return false;
    }

    virtual void bindCellReaction
    (
        activeTensionModel& tension, const dictionary& options,
        const scalarField& stretch, scalarField& ta, bool tensionLoaded
    ) override;

    //- Solve the activation once, then advance the cells
    virtual void advance
    (
        scalar t0,
        scalar dt,
        pimpleControl* pimplePtr
    ) override;

    //- The time step is the case's
    virtual bool applyModelTimeControls(Time& runTime) override
    {
        (void)runTime;
        return false;
    }

    virtual void prePace
    (
        activeTensionModel* tension,
        const dictionary& options
    ) override
    {
        if (prePacingPtr_) prePacingPtr_->pace(tension, options);
    }

    virtual bool readRestartState() override;

    virtual void writeRestartState() const override;

    virtual void exportStates() override;

    virtual void write() override;
};

} // End namespace Foam

#endif

// ************************************************************************* //
