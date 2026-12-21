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
    eikonalMyocardiumDomain

Description
    Eikonal myocardium domain.

Author
    Simao Nieto de Castro. All rights reserved.
\*---------------------------------------------------------------------------*/

#ifndef eikonalMyocardiumDomain_H
#define eikonalMyocardiumDomain_H

#include "myocardiumDomainInterface.H"
#include "eikonalEquation.H"
#include "eikonalSeeds.H"
#include "dimVoltage.H"
#include "fvMeshSubset.H"
#include "fvc.H"
#include "fvm.H"

namespace Foam
{

class eikonalVerificationModel;

class eikonalMyocardiumDomain
:
    public myocardiumDomainInterface
{
    autoPtr<fvMeshSubset> meshSubsetPtr_;
    const fvMesh& supportMesh_;
    volScalarField activationTime_;
    volScalarField sourceField_;
    const dictionary& myocardiumDict_;
    const dimensionedScalar chi_;
    const dimensionedScalar Cm_;
    volTensorField conductivity_;
    const volTensorField M_;
    const dimensionedScalar c0_;
    const Switch eikonalAdvectionDiffusionApproach_;
    const Switch conormalStabilisation_; // Conormal magnitude as the implicit diffusion coefficient
    const Switch useGraphPrePopulation_; // Initial guess by graph relaxation from the constrained cells
    const Switch sealedHeartBoundary_;
    eikonalEquation equation_;
    eikonalSeeds seeds_;
    autoPtr<eikonalVerificationModel> verificationModelPtr_;
    //- The activation is solved, or was read with a restored state
    bool solved_;

    tmp<volTensorField> initialiseConductivity() const;

    //- One Picard solve of the equation with u lagged; with release,
    //  first arrival from the second sweep on
    void picard(const volScalarField& S, const bool release, label& sweep);

    //- Picard sweeps, then a Newton solve (PETSc SNES) of the same
    //  equation with every seed held
    void newton(const volScalarField& S);

    eikonalMyocardiumDomain(const eikonalMyocardiumDomain&) = delete;
    void operator=(const eikonalMyocardiumDomain&) = delete;

protected:

    //- Keep the activation read at start-up: it belongs to a restored state
    void activationRestored()
    {
        solved_ = true;
    }

    //- Write a field of the myocardium mesh on the support mesh
    void writeField(const volScalarField& field) const;

public:

    using myocardiumDomainInterface::advance;

    //- Construct from myocardiumProperties and conductionSystemProperties
    eikonalMyocardiumDomain
    (
        const fvMesh& supportMesh,
        const word& model,
        const dictionary& myocardiumDict,
        const dictionary* cellModelPtr,
        const dictionary& conductionSystem,
        const scalar initialDeltaT,
        const bool externalPhiE
    );

    virtual ~eikonalMyocardiumDomain();

    virtual const fvMesh& mesh() const override
    {
        return activationTime_.mesh();
    }

    virtual const fvMesh& baseMesh() const override
    {
        return supportMesh_;
    }

    virtual const labelUList* subsetFaceMapPtr() const override
    {
        return
        (
            meshSubsetPtr_.valid() && meshSubsetPtr_->hasSubMesh()
          ? &meshSubsetPtr_->faceMap()
          : nullptr
        );
    }

    virtual const labelUList* subsetCellMapPtr() const override
    {
        return
        (
            meshSubsetPtr_.valid() && meshSubsetPtr_->hasSubMesh()
          ? &meshSubsetPtr_->cellMap()
          : nullptr
        );
    }

    virtual const fvMeshSubset* meshSubsetPtr() const override
    {
        return
        (
            meshSubsetPtr_.valid() && meshSubsetPtr_->hasSubMesh()
          ? meshSubsetPtr_.get()
          : nullptr
        );
    }

    virtual const Time& time() const override
    {
        return mesh().time();
    }

    //- Fatal: the eikonal myocardium has no membrane potential
    virtual const volScalarField& Vm() const override;

    virtual volScalarField& VmRef() override;

    virtual const volScalarField& activationTime() const override
    {
        return activationTime_;
    }

    virtual const volTensorField* activationMetricPtr() const override
    {
        return &M_;
    }

    virtual const dimensionedScalar* frontCoefficientPtr() const override
    {
        return &c0_;
    }

    virtual volScalarField& activationTimeField() override
    {
        return activationTime_;
    }

    virtual volScalarField& sourceField() override
    {
        return sourceField_;
    }

    //- No membrane potential
    virtual const volScalarField* VmPtr() const override
    {
        return nullptr;
    }

    virtual const volScalarField* activationTimePtr() const override
    {
        return &activationTime_;
    }

    virtual const volTensorField* conductivityPtr() const override
    {
        return &conductivity_;
    }

    virtual const dimensionedScalar* chiPtr() const override
    {
        return &chi_;
    }

    virtual const dimensionedScalar* CmPtr() const override
    {
        return &Cm_;
    }

    virtual const dimensionedScalar* c0Ptr() const override
    {
        return &c0_;
    }

    virtual void advance(scalar t0, scalar dt) override;

    virtual void advance
    (
        scalar t0,
        scalar dt,
        pimpleControl* pimplePtr
    ) override;

    virtual void write() override;

    virtual scalar suggestExplicitDeltaT(scalar maxCo) const override;

    virtual bool shouldPostProcess() const override;

    virtual void exportStates() override
    {}

    virtual void postProcess() override;

    virtual bool applyModelTimeControls(Time& runTime) override;

    virtual bool solvedOnce() const override
    {
        return true;
    }

    virtual void bindCellReaction
    (
        activeTensionModel&,
        const dictionary& options,
        const scalarField&,
        scalarField&,
        bool
    ) override
    {
        FatalIOErrorInFunction(options)
            << "This domain cannot assemble a cell reaction."
            << exit(FatalIOError);
    }

    virtual bool needsActiveTension() const override
    {
        return false;
    }

    virtual void prePace(activeTensionModel*, const dictionary&) override
    {}

    virtual reactionDiffusionDomain* reactionDiffusion() override
    {
        return nullptr;
    }

    virtual bool readRestartState() override
    {
        return false;
    }

    virtual void writeRestartState() const override
    {}

    virtual bool hasExtracellularPotential() const override
    {
        return false;
    }

    virtual const ElectromechanicalSignalProvider* provider() const override
    {
        return nullptr;
    }
};

} // End namespace Foam

#endif

// ************************************************************************* //
