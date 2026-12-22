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
    myocardiumDomainInterface

Description
    Interface for myocardium domains.

Author
    Simao Nieto de Castro. All rights reserved.
\*---------------------------------------------------------------------------*/

#ifndef myocardiumDomainInterface_H
#define myocardiumDomainInterface_H

#include "electroDomainInterface.H"
#include "electroStateProvider.H"
#include "electromechanicalSignalProvider.H"
#include "electroDomainCouplingEndpoints.H"
#include "autoPtr.H"
#include "pimpleControl.H"
#include "myocardiumMeshSubset.H"
#include "runTimeSelectionTables.H"

namespace Foam
{

class fvMesh;
class dictionary;
class ionicModel;
class activeTensionModel;
class reactionDiffusionDomain;
class electroDictionaries;

class myocardiumDomainInterface
:
    public electroDomainInterface,
    public tissueCouplingEndpoint,
    public electroStateProvider
{
public:

    //- Runtime type information
    TypeName("myocardiumDomainInterface");

    //- Domain by myocardiumModel; each domain reads the dictionaries it needs
    declareRunTimeSelectionTable
    (
        autoPtr,
        myocardiumDomainInterface,
        dictionary,
        (
            const fvMesh& mesh,
            const electroDictionaries& dicts,
            const scalar initialDeltaT
        ),
        (mesh, dicts, initialDeltaT)
    );

    //- The domain of the myocardiumModel of dicts
    static autoPtr<myocardiumDomainInterface> New
    (
        const fvMesh& mesh,
        const electroDictionaries& dicts,
        const scalar initialDeltaT
    );

    virtual ~myocardiumDomainInterface() = default;

    //- Bind the cells to an active tension model in one cell system; fatal
    //  for a domain without cells
    virtual void bindCellReaction
    (
        activeTensionModel& tension,
        const dictionary& options,
        const scalarField& stretch,
        scalarField& ta,
        bool tensionLoaded
    );

    //- Its cells advance only bound to an active tension model
    //  (bindCellReaction)
    virtual bool needsActiveTension() const
    {
        return false;
    }

    //- Solved by the first advance; later advances change none of the
    //  domain's fields
    virtual bool solvedOnce() const = 0;

    //- Pre-pace the main tissues and seed the domain, when enabled
    virtual void prePace
    (
        activeTensionModel* tension,
        const dictionary& options
    )
    {}

    //- The split reaction and diffusion steps, or nullptr when the domain
    //  does not split its step
    virtual reactionDiffusionDomain* reactionDiffusion() = 0;

    using electroDomainInterface::advance;

    //- Read the tissue's ionic restart state; false when there is none or
    //  the tissue has no ionic model
    virtual bool readRestartState()
    {
        return false;
    }

    //- Write the tissue's ionic restart state (none without an ionic model)
    virtual void writeRestartState() const
    {}

    //- Does the tissue model solve an extracellular potential (bidomain)?
    virtual bool hasExtracellularPotential() const
    {
        return false;
    }

    //- The signals for electromechanics, or nullptr
    virtual const ElectromechanicalSignalProvider* provider() const
    {
        return nullptr;
    }

    virtual const volScalarField& activationTime() const = 0;

    //- The membrane potential, writable
    virtual volScalarField& VmRef() = 0;

    virtual void advance
    (
        scalar t0,
        scalar dt,
        pimpleControl* pimplePtr
    ) = 0;

    //- One step without a PIMPLE control
    void advance(scalar t0, scalar dt) final
    {
        advance(t0, dt, nullptr);
    }

    virtual scalar suggestExplicitDeltaT(scalar maxCo) const = 0;

    virtual bool shouldPostProcess() const = 0;

    virtual void exportStates() = 0;

    virtual void postProcess() = 0;

    //- Apply the model's own time controls; true when it set them
    virtual bool applyModelTimeControls(Time& runTime) = 0;
};


} // End namespace Foam

#endif

// ************************************************************************* //
