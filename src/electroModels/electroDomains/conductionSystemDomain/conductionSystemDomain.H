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
    conductionSystemDomain

Description
    Graph-backed Purkinje/conduction-system domain.

SourceFiles
    conductionSystemDomain.C

Author
    Simao Nieto de Castro. All rights reserved.
\*---------------------------------------------------------------------------*/

#ifndef conductionSystemDomain_H
#define conductionSystemDomain_H

#include "autoPtr.H"
#include "conductionGraph.H"
#include "conductionSystemSolver.H"
#include "electroDomainCouplingEndpoints.H"
#include "electroDomainInterface.H"
#include "fvMesh.H"
#include "graphVerificationModel.H"
#include "globalIOFields.H"
#include "ionicPopulations.H"
#include "labelList.H"
#include "OFstream.H"
#include "pointField.H"
#include "purkinjeModelIO.H"
#include "scalarField.H"
#include "scalarList.H"
#include "Switch.H"
#include "PtrList.H"

namespace Foam
{

class dictionary;

class conductionSystemDomain
:
    public electroDomainInterface,
    public networkCouplingEndpoint
{
    const fvMesh& supportMesh_;
    const dictionary& coeffsDict_;

    conductionGraph graph_;
    autoPtr<conductionSystemSolver> solverPtr_;

    label rootNode_;

    labelList terminalNodes_;
    pointField nodeLocations_;
    pointField terminalLocations_;

    scalarList rootStartTimes_;
    scalar rootDuration_;
    scalar rootIntensity_;

    scalar chi_;
    scalar Cm_;

    scalarGlobalIOField Vm1D_;
    scalarGlobalIOField Iion1D_;
    scalarGlobalIOField activationTime_;

    autoPtr<ionicPopulations> populationsPtr_;
    autoPtr<graphVerificationModel> verificationModelPtr_;

    label localStartNode_;
    label nLocalNodes_;

    //- Does the network define a membrane potential?
    bool hasVm_;

    scalarField terminalCurrent_;
    scalarField terminalSource_;

    //- Junction conductance per unit network volume at each terminal [S/m^3].
    scalarField terminalJunctionCoeffs_;
    scalarField terminalTissueVm_;

    //- Tissue activation times observed at the terminals this step (-1 = none).
    scalarField terminalActivationObservations_;

    autoPtr<OFstream> outputPtr_;
    wordList exportVars_;
    wordList debugVars_;

    wordList ionicExport_;
    labelList ionicExportStateIndices_;
    labelList ionicExportAlgebraicIndices_;
    PtrList<OFstream> ionicOutputPtrs_;

    // PVD time-series index: parallel lists of physical time and VTK filename
    scalarList pvdTimes_;
    wordList   pvdFiles_;

    void readGraphFile(const dictionary& dict);
    void readRootStimulus(const dictionary& dict);
    void initialiseState(scalar initialDeltaT);
    void initialiseOutputControls();
    void openOutputFile();

    conductionSystemDomain(const conductionSystemDomain&) = delete;
    void operator=(const conductionSystemDomain&) = delete;

public:

    TypeName("conductionSystemDomain");

    static autoPtr<conductionSystemDomain> New
    (
        const fvMesh& mesh,
        const word& domainName,
        const dictionary& dict,
        scalar initialDeltaT
    );

    conductionSystemDomain
    (
        const fvMesh& mesh,
        const word& domainName,
        const dictionary& dict,
        scalar initialDeltaT
    );

    virtual ~conductionSystemDomain() = default;

    virtual const Time& time() const override
    {
        return supportMesh_.time();
    }

    virtual void advance(scalar t0, scalar dt) override;

    virtual void preProcess();

    virtual void write() override;

    virtual void end() override;

    virtual const labelList& terminalNodes() const override
    {
        return terminalNodes_;
    }

    virtual const pointField& terminalLocations() const override
    {
        return terminalLocations_;
    }

    virtual void terminalVm(scalarField& values) const override;

    virtual void terminalActivationTime(scalarField& values) const override;

    virtual void setTerminalActivationObservations
    (
        const scalarField& values
    ) override;

    //- Solver-facing, read-only. Indexed like terminalNodes().
    const scalarField& terminalActivationObservations() const
    {
        return terminalActivationObservations_;
    }

    //- Graph node driven by rootStimulus.
    label rootNode() const
    {
        return rootNode_;
    }

    //- rootStimulus start times [s]; empty when no rootStimulus is given.
    const scalarList& rootStartTimes() const
    {
        return rootStartTimes_;
    }

    virtual void setTerminalCoupling
    (
        const scalarField& terminalCurrent,
        const scalarField& terminalSource
    ) override;

    virtual void setTerminalConductances
    (
        const scalarField& conductance
    ) override;

    virtual void setTerminalTissueVm(const scalarField& tissueVm) override;

    //- Purkinje fibre radius [m] from purkinjeFibreRadius; 20 um, the
    //  order of a Purkinje cell's radius, when absent.
    scalar purkinjeFibreRadius() const;

    //- Network volume behind each terminal [m^3]: pi*purkinjeFibreRadius^2
    //  times the node's control length.
    scalarField terminalVolumes() const;

    const scalarField& terminalJunctionCoeffs() const
    {
        return terminalJunctionCoeffs_;
    }

    const scalarField& terminalTissueVm() const
    {
        return terminalTissueVm_;
    }

    virtual const scalarField* terminalResistances() const override
    {
        if (graph_.pvjResistances.empty())
        {
            return nullptr;
        }
        return &graph_.pvjResistances;
    }

    scalarField& membranePotential()
    {
        return Vm1D_;
    }

    scalarField& ionicCurrent()
    {
        return Iion1D_;
    }

    label localStartNode() const
    {
        return localStartNode_;
    }

    label nLocalNodes() const
    {
        return nLocalNodes_;
    }

    ionicModel& ionicModelRef()
    {
        if (!populationsPtr_.valid())
        {
            FatalErrorInFunction
                << "This conduction-system solver requires an ionic model, "
                << "but none was constructed."
                << exit(FatalError);
        }

        return populationsPtr_->model();
    }

    ionicModel* ionicModelPtr()
    {
        return populationsPtr_.valid() ? &populationsPtr_->model() : nullptr;
    }

    const labelList& edgeStartNodes() const
    {
        return graph_.edgeNodeA;
    }

    const labelList& edgeEndNodes() const
    {
        return graph_.edgeNodeB;
    }

    const scalarField& edgeLengths() const
    {
        return graph_.edgeLengths;
    }

    const scalarField& edgeConductances() const
    {
        return graph_.edgeConductances;
    }

    scalar chi() const
    {
        return chi_;
    }

    //- The network entry of conductionSystemProperties as the case gives it
    const dictionary& coeffsDict() const
    {
        return coeffsDict_;
    }

    scalar Cm() const
    {
        return Cm_;
    }

    const conductionGraph& graph() const
    {
        return graph_;
    }

    scalarField& activationTime()
    {
        return activationTime_;
    }

    void assembleAppliedCurrent
    (
        scalar t0,
        scalarField& appliedCurrent
    ) const;

    void reportAdvanceDiagnostics
    (
        scalar t0,
        scalar dt
    ) const;
};

} // End namespace Foam

#endif

// ************************************************************************* //
