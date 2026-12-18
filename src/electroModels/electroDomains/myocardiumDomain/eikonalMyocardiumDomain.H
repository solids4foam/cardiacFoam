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
#include "cellModelAssembly.H"
#include "ionicModel.H"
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
    volVectorField gradActivationTime_;
    labelList stimulusCellIDs_;
    const dictionary& myocardiumDict_;
    const dimensionedScalar chi_;
    const dimensionedScalar Cm_;
    volTensorField conductivity_;
    const volTensorField M_;
    volVectorField w_;
    volScalarField G_;
    const dimensionedScalar c0_;
    volVectorField a_;
    volVectorField u_;
    surfaceScalarField phiU_;
    volScalarField divPhiU_;
    const Switch eikonalAdvectionDiffusionApproach_;
    const Switch conormalStabilisation_; // Conormal magnitude as the implicit diffusion coefficient
    const Switch useGraphPrePopulation_; // Initial guess by graph relaxation from the constrained cells
    const Switch sealedHeartBoundary_;
    autoPtr<eikonalVerificationModel> verificationModelPtr_;

    //- Optional ionic cells (ionicCells yes), each excited at its
    //  activation time, and their reaction with the bound tension model
    autoPtr<ionicModel> ionicModelPtr_;
    cellModelAssembly::reactionBlocks reactionBlocks_;
    bool ionicLoaded_;
    activeTensionModel* tension_;
    const scalarField* stretch_;
    scalarField* activeStress_;
    PtrList<volScalarField> outFields_;

    tmp<volTensorField> initialiseConductivity() const;

    //- Solve the activation times
    void solveActivation(pimpleControl* pimplePtr);

    void preInitialiseFromSeeds
    (
        const labelList& constrainedCells,
        const scalarField& constrainedValues
    );

    eikonalMyocardiumDomain(const eikonalMyocardiumDomain&) = delete;
    void operator=(const eikonalMyocardiumDomain&) = delete;

public:

    //- The myocardiumModel that selects this domain
    static const word modelName;

    using myocardiumDomainInterface::advance;

    //- Construct from myocardiumProperties and conductionSystemProperties
    eikonalMyocardiumDomain
    (
        const fvMesh& supportMesh,
        const dictionary& myocardiumDict,
        const dictionary& conductionSystem
    );

    virtual ~eikonalMyocardiumDomain();

    //- Own the ionic cells (ionicCells yes); their model integrates its own
    //  voltage and has one point per cell of this domain
    void setIonicModel(autoPtr<ionicModel>&& model);

    virtual ionicModel* ionicModelPtr() override
    {
        return ionicModelPtr_.get();
    }

    //- The ionic cells, or nullptr without ionicCells
    virtual const ElectromechanicalSignalProvider* provider() const override
    {
        return ionicModelPtr_.get();
    }

    //- Mount the ionic cells with the tension model, excited at the
    //  activation time
    virtual void bindCellReaction
    (
        activeTensionModel& tension, const dictionary& options,
        const scalarField& stretch, scalarField& ta, bool tensionLoaded
    ) override;

    virtual void advanceCellReaction(scalar t0, scalar dt) override;

    //- With ionic cells the activation is solved once
    virtual bool solvesActivationOnce() const override
    {
        return ionicModelPtr_.valid();
    }

    virtual bool readRestartState() override;

    virtual void writeRestartState() const override;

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

    //- Fatal: the eikonal myocardium has no membrane potential field
    virtual const volScalarField& Vm() const override;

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

    //- Ionic output variables of the ionic cells
    virtual void exportStates() override;

    virtual void postProcess() override;

    virtual bool applyModelTimeControls(Time& runTime) override;
};

} // End namespace Foam

#endif

// ************************************************************************* //
