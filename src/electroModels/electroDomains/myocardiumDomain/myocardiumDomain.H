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
    myocardiumDomain

Description
    Concrete myocardium domain.

Author
    Simao Nieto de Castro. All rights reserved.
\*---------------------------------------------------------------------------*/

#ifndef myocardiumDomain_H
#define myocardiumDomain_H

#include "myocardiumDomainInterface.H"
#include "reactionDiffusionDomain.H"
#include "myocardiumPrePacing.H"
#include "electromechanicalSignalProvider.H"
#include "ionicModel.H"
#include "cellReaction.H"
#include "electroVerificationModel.H"
#include "dimVoltage.H"
#include "electroVolumeFieldDomain.H"
#include "fvMeshSubset.H"
#include "myocardiumSolver.H"
#include "stimulusIO.H"
#include "Switch.H"
#include "electroporation.H"

namespace Foam
{

class myocardiumDomain
:
    public myocardiumDomainInterface,
    public reactionDiffusionDomain,
    public electroVolumeFieldDomain
{
protected:

    //- The ionic populations and the verification model (null without
    //  one), owned here and declared first: the members below refer to them
    autoPtr<ionicPopulations> populationsPtr_;
    autoPtr<electroVerificationModel> verificationModelPtr_;

    autoPtr<fvMeshSubset> meshSubsetPtr_;
    const fvMesh& supportMesh_;
    const fvMesh& myocardiumMesh_;
    autoPtr<myocardiumSolver> diffusionSolverPtr_;
    volScalarField Vm_;
    volScalarField sourceField_;
    volScalarField implicitSourceCoeff_;
    volScalarField Iion_;
    volScalarField IionOld_;
    volScalarField IionOldOld_;
    volScalarField VmPrev_;
    volScalarField VmRate_;
    volScalarField activationTime_;
    PtrList<volScalarField> outFields_;
    wordList preProcessFieldNames_;
    PtrList<volScalarField> preProcessFields_;
    wordList postProcessFieldNames_;
    PtrList<volScalarField> postProcessFields_;
    ionicModel& ionicModel_;
    cellReaction reaction_;
    const dictionary& myocardiumDict_;
    const dimensionedScalar chi_;
    const dimensionedScalar Cm_;
    ExternalStimulusProtocol externalStimulus_;
    Switch useExplicitAlgorithm_;
    word timeCouplingScheme_;
    scalar activationThreshold_;
    bool setDeltaT_;

    //- Null without an 'electroporation' sub-dictionary
    autoPtr<electroporation> electroporationPtr_;

    //- Single-cell pre-pacing; null unless constant/prePacingProperties
    //  enables it for a fresh start
    autoPtr<myocardiumPrePacing> prePacingPtr_;

    void updateExternalStimulusCurrent
    (
        volScalarField& externalStimulusCurrent,
        const ExternalStimulusProtocol& externalStimulus,
        scalar t0
    ) const;

    void updateActivationTime();

    //- Recompute Iion_ at the freshly solved Vm_ without advancing the state
    void refreshIonicCurrent(scalar t);

    //- Fatal when the ionic model has an active stimulus protocol: the PDE
    //  externalStimulus is the only stimulus of a reaction-diffusion heart
    void validateNoIonicStimulus() const;

    //- Vm from the loaded ionic state, unless the start time has a Vm file
    void setVmFromRestartState();

    //- Does the start time hold a Vm file for this myocardium?
    bool hasStartTimeVm() const;

    void bindBidomainField(volScalarField& phiE);

    void initialiseProcessing();

    //- Is the semi-implicit (SBDF2) coupling selected?
    bool usesSbdf2Scheme() const
    {
        return timeCouplingScheme_ == "sbdf2";
    }

    //- Time steps taken since this run started, counting the current one.
    //  The Iion and Vm histories of sbdf2 are not written, so a restarted
    //  run rebuilds them exactly as a run from t = 0 does.
    label stepsThisRun() const
    {
        return mesh().time().timeIndex() - mesh().time().startTimeIndex();
    }

    //- Is there enough Iion history for the second-order source extrapolation?
    bool usesSbdf2Coupling() const
    {
        return usesSbdf2Scheme() && stepsThisRun() >= 3;
    }

    //- Is there enough Vm history to build the linear Vm extrapolant?
    bool usesSbdf2VmRate() const
    {
        return usesSbdf2Scheme() && stepsThisRun() >= 2;
    }

public:

    using myocardiumDomainInterface::advance;

    //- Number of myocardium cells: those of the cellZone, or all
    static label configuredCellCount
    (
        const fvMesh& mesh,
        const dictionary& myocardiumDict
    );

    //- Construct the heart sub-mesh, the ionic populations of the cell
    //  model and the myocardiumSolver kernel <model>Solver
    myocardiumDomain
    (
        const fvMesh& supportMesh,
        const word& model,
        const dictionary& myocardiumDict,
        const dictionary* cellModelPtr,
        const dictionary& conductionSystem,
        const scalar initialDeltaT,
        const bool externalPhiE
    );

    virtual ~myocardiumDomain() = default;

    virtual const fvMesh& mesh() const override
    {
        return Vm_.mesh();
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
        return Vm_.mesh().time();
    }

    virtual const volScalarField& Vm() const override
    {
        return Vm_;
    }

    virtual const volScalarField* VmPtr() const override
    {
        return &Vm_;
    }

    virtual const volScalarField* activationTimePtr() const override
    {
        return &activationTime_;
    }

    virtual const volScalarField* phiEPtr() const override
    {
        return diffusionSolverPtr_->phiEPtr();
    }

    virtual const electroVerificationModel* verificationModel() const override
    {
        return verificationModelPtr_.get();
    }

    virtual const volTensorField* conductivityPtr() const override
    {
        return diffusionSolverPtr_->conductivityPtr();
    }

    virtual const volTensorField* intracellularConductivityPtr() const override
    {
        return diffusionSolverPtr_->intracellularConductivityPtr();
    }

    virtual const volTensorField* extracellularConductivityPtr() const override
    {
        return diffusionSolverPtr_->extracellularConductivityPtr();
    }

    virtual volScalarField& sourceField() override
    {
        return sourceField_;
    }

    void bindCellReaction
    (
        activeTensionModel& tension, const dictionary& options,
        const scalarField& stretch, scalarField& ta, bool tensionLoaded
    ) override;

    virtual ionicModel* ionicModelPtr() override
    {
        return &ionicModel_;
    }

    virtual volScalarField* implicitSourceCoeffPtr() override
    {
        return &implicitSourceCoeff_;
    }

    virtual bool hasExtracellularPotential() const override
    {
        return diffusionSolverPtr_->hasExtracellularPotential();
    }

    virtual const volScalarField& implicitSourceCoeff() const override
    {
        return implicitSourceCoeff_;
    }

    virtual const volScalarField& activationTime() const override
    {
        return activationTime_;
    }

    virtual volScalarField& activationTimeField() override
    {
        return activationTime_;
    }

    virtual const ElectromechanicalSignalProvider* provider() const override
    {
        return &ionicModel_;
    }

    virtual volScalarField& VmRef() override
    {
        return Vm_;
    }

    virtual const volScalarField& Iion() const override
    {
        return Iion_;
    }

    //- Iion, or under sbdf2 (from the third step of the run) its
    //  extrapolation I^n + r (I^n - I^(n-1)), r = dt/dt_old
    virtual tmp<volScalarField> ionicCurrentForImplicitDiffusion()
        const override;

    virtual const dimensionedScalar& chi() const override
    {
        return chi_;
    }

    virtual const dimensionedScalar& Cm() const override
    {
        return Cm_;
    }

    virtual void prepareTimeStep(scalar t0, scalar dt) override;

    virtual void advance(scalar t0, scalar dt) override;

    virtual void advance
    (
        scalar t0,
        scalar dt,
        pimpleControl* pimplePtr
    ) override;

    virtual void write() override;

    //- Read the ionic restart state of the support mesh; when loaded and
    //  the start time has no Vm file, set Vm from it
    virtual bool readRestartState() override;

    virtual void writeRestartState() const override;

    virtual bool needsActiveTension() const override
    {
        return false;
    }

    virtual bool solvedOnce() const override
    {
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

    virtual reactionDiffusionDomain* reactionDiffusion() override
    {
        return this;
    }

    virtual void solveReactionStep(scalar t0, scalar dt) override;

    virtual void solveDiffusionStep
    (
        scalar t0,
        scalar dt,
        pimpleControl* pimplePtr
    ) override;

    virtual void solveDiffusionStepOnce
    (
        scalar t0,
        scalar dt,
        pimpleControl* pimplePtr
    ) override;

    virtual void finalizeDiffusionStep(scalar t0, scalar dt) override;

    virtual void bindExternalPhiE(const volScalarField& heartPhiE) override;

    virtual void bindVerificationPhiE
    (
        volScalarField& globalPhiE,
        const labelUList& heartCellMap
    ) override;

    virtual void unbindExternalPhiE() override;

    virtual scalar suggestExplicitDeltaT(scalar maxCo) const override;

    virtual bool applyModelTimeControls(Time& runTime) override;

    virtual bool shouldPostProcess() const override;

    virtual void exportStates() override;

    virtual void exportPostProcessFields();

    virtual void postProcess() override;
};


} // End namespace Foam

#endif

// ************************************************************************* //
