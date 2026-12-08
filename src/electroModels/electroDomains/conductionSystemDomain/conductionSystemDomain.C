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

#include "conductionSystemDomain.H"

#include "DynamicList.H"
#include "IOdictionary.H"
#include "PstreamReduceOps.H"
#include "ionicVariableCompatibility.H"
#include "mathematicalConstants.H"

namespace Foam
{

defineTypeNameAndDebug(conductionSystemDomain, 0);

namespace
{

void initialiseGraphStateField
(
    scalarGlobalIOField& field,
    const scalarField& defaultValues
)
{
    if (!purkinjeModelIO::readGlobalField(field))
    {
        field = defaultValues;
        return;
    }

    if (field.size() != defaultValues.size())
    {
        FatalErrorInFunction
            << field.name() << " size " << field.size()
            << " does not match graph size " << defaultValues.size()
            << exit(FatalError);
    }
}

} // End anonymous namespace


autoPtr<conductionSystemDomain> conductionSystemDomain::New
(
    const fvMesh& mesh,
    const word& domainName,
    const dictionary& dict,
    scalar initialDeltaT
)
{
    const word domainType
    (
        dict.lookupOrDefault<word>
        (
            "conductionSystemDomain",
            "purkinjeGraphModel"
        )
    );

    if (domainType != "purkinjeGraphModel")
    {
        FatalErrorInFunction
            << "Unsupported conductionSystemDomain type '" << domainType
            << "'. Only 'purkinjeGraphModel' is supported."
            << exit(FatalError);
    }

    return autoPtr<conductionSystemDomain>
    (
        new conductionSystemDomain(mesh, domainName, dict, initialDeltaT)
    );
}


void conductionSystemDomain::readGraphFile(const dictionary& dict)
{
    const word graphFile(dict.get<word>("graphFile"));

    IOdictionary graphDict
    (
        IOobject
        (
            graphFile,
            supportMesh_.time().caseConstant(),
            supportMesh_.time(),
            IOobject::MUST_READ,
            IOobject::NO_WRITE,
            false
        )
    );

    graph_.readFromDict(graphDict);

    const scalar purkinjeConductivity =
        dict.lookupOrDefault<scalar>("purkinjeConductivity", 1.0);

    graph_.edgeConductances *= purkinjeConductivity;

    Info<< "Purkinje conductivity: " << purkinjeConductivity
        << " S/m, times each edge's graph conductance" << nl << endl;

    rootNode_ = graphDict.get<label>("rootNode");
    terminalNodes_ = labelList(graphDict.lookup("pvjNodes"));
    nodeLocations_ = pointField(graphDict.lookup("points"));
    terminalLocations_ = pointField(graphDict.lookup("pvjLocations"));

    if (rootNode_ < 0 || rootNode_ >= graph_.nNodes)
    {
        FatalErrorInFunction
            << "rootNode " << rootNode_ << " is outside graph node range [0,"
            << graph_.nNodes - 1 << "]."
            << exit(FatalError);
    }

    if (terminalNodes_.size() != terminalLocations_.size())
    {
        FatalErrorInFunction
            << "pvjNodes and pvjLocations from graph file '" << graphFile
            << "' must have the same size. pvjNodes.size()="
            << terminalNodes_.size()
            << " pvjLocations.size()=" << terminalLocations_.size()
            << exit(FatalError);
    }

    if (nodeLocations_.size() != graph_.nNodes)
    {
        FatalErrorInFunction
            << "points from graph file '" << graphFile
            << "' must have one coordinate per graph node. points.size()="
            << nodeLocations_.size()
            << " graph nodes=" << graph_.nNodes
            << exit(FatalError);
    }

    forAll(terminalNodes_, i)
    {
        if (terminalNodes_[i] < 0 || terminalNodes_[i] >= graph_.nNodes)
        {
            FatalErrorInFunction
                << "pvjNodes[" << i << "]=" << terminalNodes_[i]
                << " is outside graph node range [0,"
                << graph_.nNodes - 1 << "]."
                << exit(FatalError);
        }
    }

}


void conductionSystemDomain::readRootStimulus(const dictionary& dict)
{
    rootStartTimes_.clear();

    if (!dict.found("rootStimulus"))
    {
        rootDuration_ = 0.0;
        rootIntensity_ = 0.0;
        return;
    }

    const dictionary& rsDict = dict.subDict("rootStimulus");

    if (rsDict.found("startTimeList"))
    {
        rsDict.lookup("startTimeList") >> rootStartTimes_;
    }
    else
    {
        rootStartTimes_.setSize(1);
        rootStartTimes_[0] = rsDict.get<scalar>("startTime");
    }

    rootDuration_ = rsDict.lookupOrDefault<scalar>("duration", 0.0);
    rootIntensity_ = rsDict.lookupOrDefault<scalar>("intensity", 0.0);

    if (rsDict.found("node"))
    {
        rootNode_ = rsDict.get<label>("node");
    }

    Info<< "Purkinje root stimulus: node=" << rootNode_
        << ", startTimes=" << rootStartTimes_
        << ", duration=" << rootDuration_
        << ", intensity=" << rootIntensity_ << nl << endl;
}


void conductionSystemDomain::initialiseState(const scalar initialDeltaT)
{
    label N = graph_.nNodes;
    label nodesPerProc = N / Pstream::nProcs();
    localStartNode_ = Pstream::myProcNo() * nodesPerProc;
    label endNode = (Pstream::myProcNo() == Pstream::nProcs() - 1) ? N : localStartNode_ + nodesPerProc;
    nLocalNodes_ = endNode - localStartNode_;

    if (solverPtr_->requiresIonicModel())
    {
        if (!coeffsDict_.isDict("ionic"))
        {
            FatalIOErrorInFunction(coeffsDict_)
                << "Conduction network '" << coeffsDict_.dictName()
                << "' is solved by conductionSystemSolver "
                << solverPtr_->type() << ", which integrates a cell model: "
                << "give the network an ionic sub-dictionary with its "
                << "ionicModel."
                << exit(FatalIOError);
        }

        ionicModelPtr_ = ionicModel::New
        (
            coeffsDict_.subDict("ionic"),
            nLocalNodes_,
            initialDeltaT,
            false
        );

        ionicModelPtr_->setRestartStateName
        (
            IOobject::groupName
            (
                ionicModelPtr_->restartStateName(),
                Vm1D_.group()
            )
        );

        // The network's nodes are not mesh cells: its ionic state is one
        // file in the case root, of which this processor holds its block
        restartStateIO::Block block;
        block.global = true;
        block.start = localStartNode_;
        block.nGlobal = N;
        ionicModelPtr_->setRestartStateBlock(block);

        ionicModelPtr_->readRestartState(supportMesh_);
    }

    // Node Vm from the ionic model's initial state or the network solver
    scalarField initialVm(graph_.nNodes, Zero);

    if (ionicModelPtr_.valid())
    {
        scalarField localVm(nLocalNodes_, Zero);

        if (!ionicModelPtr_->VmFromState(localVm))
        {
            FatalErrorInFunction
                << "Network ionic model " << ionicModelPtr_->type()
                << " does not expose its initial state." << exit(FatalError);
        }

        SubList<scalar>(initialVm, nLocalNodes_, localStartNode_) = localVm;
        Pstream::listCombineReduce(initialVm, plusEqOp<scalar>());
        hasVm_ = true;
    }
    else
    {
        hasVm_ = solverPtr_->initialVm(initialVm);
    }

    initialiseGraphStateField(Vm1D_, initialVm);

    Iion1D_.setSize(graph_.nNodes, 0.0);

    scalarField initialActivationTime(graph_.nNodes, -1.0);

    if (!rootStartTimes_.empty())
    {
        scalar earliestRootStart = rootStartTimes_[0];
        forAll(rootStartTimes_, beatI)
        {
            if (rootStartTimes_[beatI] < earliestRootStart)
            {
                earliestRootStart = rootStartTimes_[beatI];
            }
        }

        if (earliestRootStart <= SMALL)
        {
            initialActivationTime[rootNode_] = earliestRootStart;
        }
    }

    initialiseGraphStateField(activationTime_, initialActivationTime);

    terminalCurrent_.setSize(terminalNodes_.size(), 0.0);
    terminalSource_.setSize(terminalNodes_.size(), 0.0);
    terminalJunctionCoeffs_.setSize(terminalNodes_.size(), 0.0);
    terminalTissueVm_.setSize(terminalNodes_.size(), 0.0);
    terminalActivationObservations_.setSize(terminalNodes_.size(), -1.0);

    if (ionicModelPtr_.valid())
    {
        Info<< "conductionSystemDomain ionic model: "
            << ionicModelPtr_->type() << nl << endl;
    }
}


void conductionSystemDomain::initialiseOutputControls()
{
    const dictionary& ovDict = coeffsDict_.subOrEmptyDict("outputVariables");

    // An activation-only network has no Vm to export by default
    wordList userExport = ovDict.getOrDefault<wordList>
    (
        "export",
        hasVm_
      ? wordList{"Vm", "IcouplingSource"}
      : wordList{"IcouplingSource"}
    );

    if (ionicModelPtr_.valid())
    {
        purkinjeModelIO::ResolvedTokens resolved = purkinjeModelIO::filterTokens
        (
            userExport,
            ionicModelPtr_->ioStateNames(),
            ionicModelPtr_->ioNumStates(),
            ionicModelPtr_->ioAlgebraicNames(),
            ionicModelPtr_->ioNumAlgebraic()
        );

        exportVars_ = resolved.networkTokens;
        ionicExport_ = resolved.ionicTokens;

        if (resolved.unknownTokens.size() > 0)
        {
            wordList valid
            (
                ionicVariableCompatibility::variableNames
                (
                    ionicModelPtr_->ioStateNames(),
                    ionicModelPtr_->ioNumStates(),
                    ionicModelPtr_->ioAlgebraicNames(),
                    ionicModelPtr_->ioNumAlgebraic()
                )
            );
            valid.append(purkinjeModelIO::networkTokenNames());
            ionicVariableCompatibility::reportUnknownVariables
            (
                "Purkinje network", resolved.unknownTokens, valid
            );
        }

        ionicExportStateIndices_.setSize(ionicExport_.size(), -1);
        ionicExportAlgebraicIndices_.setSize(ionicExport_.size(), -1);

        forAll(ionicExport_, i)
        {
            const word& var = ionicExport_[i];
            bool isVmDummy = false;
            label sIdx = -1;
            label aIdx = -1;
            label rIdx = -1;

            ionicVariableCompatibility::resolveVariable
            (
                var,
                ionicModelPtr_->ioStateNames(),
                ionicModelPtr_->ioNumStates(),
                ionicModelPtr_->ioAlgebraicNames(),
                ionicModelPtr_->ioNumAlgebraic(),
                isVmDummy,
                sIdx,
                aIdx,
                rIdx
            );

            if (sIdx >= 0)
            {
                ionicExportStateIndices_[i] = sIdx;
            }
            else if (aIdx >= 0)
            {
                ionicExportAlgebraicIndices_[i] = aIdx;
            }
        }
    }
    else
    {
        DynamicList<word> unknown;

        for (const word& var : userExport)
        {
            if (!purkinjeModelIO::networkTokenNames().found(var))
            {
                unknown.append(var);
            }
        }

        if (!unknown.empty())
        {
            ionicVariableCompatibility::reportUnknownVariables
            (
                "Purkinje network",
                unknown,
                purkinjeModelIO::networkTokenNames()
            );
        }

        exportVars_ = userExport;
    }

    debugVars_ = ovDict.getOrDefault<wordList>
    (
        "debug",
        wordList()
    );

    const wordList debugNames({"Vm", "Iion"});
    DynamicList<word> unknownDebug;

    for (const word& var : debugVars_)
    {
        if (!debugNames.found(var))
        {
            unknownDebug.append(var);
        }
    }

    if (!unknownDebug.empty())
    {
        ionicVariableCompatibility::reportUnknownVariables
        (
            "Purkinje network debug", unknownDebug, debugNames
        );
    }

    if (!hasVm_ && (exportVars_.found("Vm") || debugVars_.found("Vm")))
    {
        FatalIOErrorInFunction(coeffsDict_)
            << "Network '" << Vm1D_.group() << "' solves activation times "
            << "only and "
            << "has no Vm to export. Remove Vm from outputVariables."
            << exit(FatalIOError);
    }
}


void conductionSystemDomain::openOutputFile()
{
    if (!Pstream::master())
    {
        return;
    }

    DynamicList<word> colNames;

    for (const word& var : exportVars_)
    {
        if (var == "Vm")
        {
            for (label nodeI = 0; nodeI < graph_.nNodes; ++nodeI)
            {
                colNames.append("node" + Foam::name(nodeI) + "_Vm_V");
            }
        }
        else if (var == "Iion")
        {
            for (label nodeI = 0; nodeI < graph_.nNodes; ++nodeI)
            {
                colNames.append("node" + Foam::name(nodeI) + "_Iion");
            }
        }
        else if (var == "activationTime")
        {
            for (label nodeI = 0; nodeI < graph_.nNodes; ++nodeI)
            {
                colNames.append("node" + Foam::name(nodeI) + "_activationTime");
            }
        }
        else if (var == "IcouplingSource")
        {
            forAll(terminalNodes_, i)
            {
                colNames.append("pvj" + Foam::name(i) + "_IcouplingSource_Am3");
            }
        }
        else if (var == "IcouplingCurrent")
        {
            forAll(terminalNodes_, i)
            {
                colNames.append("pvj" + Foam::name(i) + "_IcouplingCurrent");
            }
        }
    }

    const fileName outDir(time().globalPath()/"postProcessing");
    outputPtr_ = purkinjeModelIO::openTimeSeries
    (
        outDir,
        "purkinjeNetwork.dat",
        colNames,
        time().value()
    );

    if (time().value() > 0)
    {
        purkinjeModelIO::readVTKSeries
        (
            outDir/"purkinjeNetworkVTK"/"purkinjeNetwork.vtk.series",
            time().value(),
            pvdTimes_,
            pvdFiles_
        );
    }

    ionicOutputPtrs_.setSize(ionicExport_.size());
    forAll(ionicExport_, i)
    {
        const word& var = ionicExport_[i];
        DynamicList<word> ionicColNames(graph_.nNodes);
        for (label nodeI = 0; nodeI < graph_.nNodes; ++nodeI)
        {
            ionicColNames.append("node" + Foam::name(nodeI) + "_" + var);
        }

        ionicOutputPtrs_.set
        (
            i,
            purkinjeModelIO::openTimeSeries
            (
                outDir,
                "purkinjeNetwork_" + var + ".dat",
                ionicColNames,
                time().value()
            ).ptr()
        );
    }
}


conductionSystemDomain::conductionSystemDomain
(
    const fvMesh& mesh,
    const word& domainName,
    const dictionary& dict,
    const scalar initialDeltaT
)
:
    supportMesh_(mesh),
    coeffsDict_(dict),
    graph_(),
    solverPtr_(conductionSystemSolver::New(mesh, coeffsDict_)),
    rootNode_(0),
    terminalNodes_(),
    nodeLocations_(),
    terminalLocations_(),
    rootStartTimes_(),
    rootDuration_(0.0),
    rootIntensity_(0.0),
    chi_(coeffsDict_.get<scalar>("chi")),
    Cm_(coeffsDict_.get<scalar>("cm")),
    Vm1D_
    (
        IOobject
        (
            IOobject::groupName("Vm", domainName),
            supportMesh_.time().timeName(),
            supportMesh_,
            IOobject::READ_IF_PRESENT,
            IOobject::NO_WRITE
        ),
        0
    ),
    Iion1D_
    (
        IOobject
        (
            IOobject::groupName("ionicCurrent", domainName),
            supportMesh_.time().timeName(),
            supportMesh_,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        0
    ),
    activationTime_
    (
        IOobject
        (
            IOobject::groupName("activationTime", domainName),
            supportMesh_.time().timeName(),
            supportMesh_,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        0
    ),
    ionicModelPtr_(nullptr),
    verificationModelPtr_(nullptr),
    localStartNode_(-1),
    nLocalNodes_(0),
    hasVm_(false),
    terminalCurrent_(),
    terminalSource_(),
    terminalJunctionCoeffs_(),
    terminalTissueVm_(),
    outputPtr_(),
    exportVars_(),
    debugVars_(),
    pvdTimes_(),
    pvdFiles_()
{
    readGraphFile(coeffsDict_);
    readRootStimulus(coeffsDict_);
    initialiseState(initialDeltaT);
    initialiseOutputControls();

    if (coeffsDict_.found("verificationModel"))
    {
        verificationModelPtr_ = graphVerificationModel::New
        (
            coeffsDict_.subDict("verificationModel")
        );
    }

    preProcess();
    openOutputFile();
}


void conductionSystemDomain::preProcess()
{
    if (verificationModelPtr_.valid())
    {
        verificationModelPtr_->preProcess
        (
            time(),
            ionicModelPtr_.valid() ? &ionicModelPtr_() : nullptr,
            Vm1D_,
            nodeLocations_,
            localStartNode_
        );
    }
}


void conductionSystemDomain::advance(scalar t0, scalar dt)
{
    solverPtr_->advance(*this, t0, dt);

    // Consumed by the solver above; cleared for the next coupling phase.
    terminalActivationObservations_ = -1.0;
}


void conductionSystemDomain::assembleAppliedCurrent
(
    scalar t0,
    scalarField& appliedCurrent
) const
{
    appliedCurrent = 0.0;

    forAll(rootStartTimes_, beatI)
    {
        const scalar tStart = rootStartTimes_[beatI];

        if (t0 < tStart || t0 > (tStart + rootDuration_))
        {
            continue;
        }

        appliedCurrent[rootNode_] += rootIntensity_;
    }
}


void conductionSystemDomain::reportAdvanceDiagnostics
(
    scalar t0,
    scalar dt
) const
{
    if (!debugVars_.size() || time().timeIndex() % 10 != 0)
    {
        return;
    }

    Info<< "[PurkinjeGraph] timeIndex=" << time().timeIndex()
        << " t=" << t0
        << " dt=" << dt;

    if (debugVars_.found("Vm"))
    {
        Info<< " Vm1D[min,max]=[" << gMin(Vm1D_) << ", " << gMax(Vm1D_) << "]";
    }

    if (debugVars_.found("Iion"))
    {
        Info<< " Iion1D[min,max]=[" << gMin(Iion1D_) << ", " << gMax(Iion1D_) << "]";
    }

    Info<< endl;
}


void conductionSystemDomain::terminalVm(scalarField& values) const
{
    if (!hasVm_)
    {
        FatalErrorInFunction
            << "Network '" << Vm1D_.group() << "' solves activation times "
            << "only and "
            << "has no membrane potential to couple." << exit(FatalError);
    }

    values.setSize(terminalNodes_.size());
    values = 0.0;

    forAll(terminalNodes_, i)
    {
        values[i] = Vm1D_[terminalNodes_[i]];
    }
}


void conductionSystemDomain::terminalActivationTime(scalarField& values) const
{
    values.setSize(terminalNodes_.size());
    values = -1.0;

    forAll(terminalNodes_, i)
    {
        values[i] = activationTime_[terminalNodes_[i]];
    }
}


void conductionSystemDomain::setTerminalActivationObservations
(
    const scalarField& values
)
{
    if (values.size() != terminalNodes_.size())
    {
        FatalErrorInFunction
            << "Expected " << terminalNodes_.size()
            << " terminal activation observations but received "
            << values.size()
            << exit(FatalError);
    }

    terminalActivationObservations_ = values;
}


void conductionSystemDomain::setTerminalCoupling
(
    const scalarField& terminalCurrent,
    const scalarField& terminalSource
)
{
    if (terminalCurrent.size() != terminalNodes_.size())
    {
        FatalErrorInFunction
            << "Expected " << terminalNodes_.size()
            << " terminalCurrent values but received "
            << terminalCurrent.size()
            << exit(FatalError);
    }

    if (terminalSource.size() != terminalNodes_.size())
    {
        FatalErrorInFunction
            << "Expected " << terminalNodes_.size()
            << " terminalSource values but received "
            << terminalSource.size()
            << exit(FatalError);
    }

    terminalCurrent_ = terminalCurrent;
    terminalSource_ = terminalSource;
}


void conductionSystemDomain::setTerminalConductances
(
    const scalarField& conductance
)
{
    terminalJunctionCoeffs_ = conductance/terminalVolumes();
}


void conductionSystemDomain::setTerminalTissueVm(const scalarField& tissueVm)
{
    terminalTissueVm_ = tissueVm;
}


scalar conductionSystemDomain::purkinjeFibreRadius() const
{
    return coeffsDict_.lookupOrDefault<scalar>("purkinjeFibreRadius", 2e-5);
}


scalarField conductionSystemDomain::terminalVolumes() const
{
    const scalar area = constant::mathematical::pi*sqr(purkinjeFibreRadius());

    // The control length of monodomain1DSolver: half of each incident edge.
    scalarField controlLength(graph_.nNodes, Zero);
    forAll(graph_.edgeNodeA, edgeI)
    {
        controlLength[graph_.edgeNodeA[edgeI]] += 0.5*graph_.edgeLengths[edgeI];
        controlLength[graph_.edgeNodeB[edgeI]] += 0.5*graph_.edgeLengths[edgeI];
    }

    scalarField volumes(terminalNodes_.size());
    forAll(terminalNodes_, i)
    {
        volumes[i] = area*controlLength[terminalNodes_[i]];
    }

    return volumes;
}


void conductionSystemDomain::end()
{
    if (verificationModelPtr_.valid())
    {
        verificationModelPtr_->postProcess
        (
            time(),
            ionicModelPtr_.valid() ? &ionicModelPtr_() : nullptr,
            Vm1D_,
            nodeLocations_,
            localStartNode_
        );
    }
}


void conductionSystemDomain::write()
{
    if (!time().outputTime())
    {
        return;
    }

    if (ionicModelPtr_.valid())
    {
        purkinjeModelIO::writeGlobalField(Vm1D_);
        purkinjeModelIO::writeGlobalField(Iion1D_);

        if (ionicModelPtr_->supportsRestartState())
        {
            ionicModelPtr_->writeRestartState(supportMesh_);
        }
    }
    purkinjeModelIO::writeGlobalField(activationTime_);
    solverPtr_->write();

    DynamicList<scalar> values;
    for (const word& var : exportVars_)
    {
        if (var == "Vm")
        {
            forAll(Vm1D_, i)
            {
                values.append(Vm1D_[i]);
            }
        }
        else if (var == "Iion")
        {
            forAll(Iion1D_, i)
            {
                values.append(Iion1D_[i]);
            }
        }
        else if (var == "activationTime")
        {
            forAll(activationTime_, i)
            {
                values.append(activationTime_[i]);
            }
        }
        else if (var == "IcouplingSource")
        {
            forAll(terminalSource_, i)
            {
                values.append(terminalSource_[i]);
            }
        }
        else if (var == "IcouplingCurrent")
        {
            forAll(terminalCurrent_, i)
            {
                values.append(terminalCurrent_[i]);
            }
        }
    }

    if (Pstream::master() && outputPtr_.valid())
    {
        purkinjeModelIO::writeRow(outputPtr_.ref(), time().value(), values);
    }

    PtrList<scalarField> ionicFields(ionicExport_.size());

    if (ionicModelPtr_.valid() && ionicExport_.size() > 0)
    {
        const auto* statesPtr = ionicModelPtr_->ioStatesPtr();
        const auto* algebraicPtr = ionicModelPtr_->ioAlgebraicPtr();

        forAll(ionicExport_, i)
        {
            scalarField varField(graph_.nNodes, 0.0);
            label sIdx = ionicExportStateIndices_[i];
            label aIdx = ionicExportAlgebraicIndices_[i];

            if (sIdx >= 0 && statesPtr)
            {
                for (label localI = 0; localI < nLocalNodes_; ++localI)
                {
                    varField[localStartNode_ + localI] =
                        (*statesPtr)[localI][sIdx];
                }
            }
            else if (aIdx >= 0 && algebraicPtr)
            {
                for (label localI = 0; localI < nLocalNodes_; ++localI)
                {
                    varField[localStartNode_ + localI] =
                        (*algebraicPtr)[localI][aIdx];
                }
            }

            if (Pstream::parRun())
            {
                Pstream::listCombineGather(varField, plusEqOp<scalar>());
            }

            ionicFields.set(i, new scalarField(varField));

            if (Pstream::master() && ionicOutputPtrs_.set(i))
            {
                DynamicList<scalar> ionicValues(varField.size());
                forAll(varField, nodeI)
                {
                    ionicValues.append(varField[nodeI]);
                }
                purkinjeModelIO::writeRow(ionicOutputPtrs_[i], time().value(), ionicValues);
            }
        }
    }

    if (Pstream::master())
    {
        const fileName vtkDir
        (
            time().globalPath()/"postProcessing"/"purkinjeNetworkVTK"
        );

        char buf[32];
        snprintf(buf, sizeof(buf), "purkinjeNetwork_%06d.vtk", int(time().timeIndex()));
        const word vtkFilename(buf);

        wordList diagNames;
        PtrList<scalarField> diagFields;
        if (solverPtr_.valid())
        {
            solverPtr_->diagnosticFields(diagNames, diagFields);
        }

        const label nIonic = ionicExport_.size();
        const label nDiag = diagNames.size();

        wordList vtkNames(1 + nIonic + nDiag);
        PtrList<scalarField> vtkFields(1 + nIonic + nDiag);

        vtkNames[0] = "activationTime";
        vtkFields.set(0, new scalarField(activationTime_));

        forAll(ionicExport_, i)
        {
            vtkNames[1 + i] = ionicExport_[i];
            vtkFields.set(1 + i, new scalarField(ionicFields[i]));
        }

        forAll(diagNames, i)
        {
            vtkNames[1 + nIonic + i] = diagNames[i];
            vtkFields.set(1 + nIonic + i, new scalarField(diagFields[i]));
        }

        const bool writeGraphVm = solverPtr_.valid() && solverPtr_->writesGraphVm();
        const bool writeGraphIion = solverPtr_.valid() && solverPtr_->writesGraphIion();

        PtrList<scalarField> vtkFieldsWithVmIion(vtkFields.size() + writeGraphVm + writeGraphIion);
        wordList vtkNamesWithVmIion(vtkNames.size() + writeGraphVm + writeGraphIion);

        label outI = 0;
        if (writeGraphVm)
        {
            vtkNamesWithVmIion[outI] = "Vm_V";
            vtkFieldsWithVmIion.set(outI, new scalarField(Vm1D_));
            ++outI;
        }

        if (writeGraphIion)
        {
            vtkNamesWithVmIion[outI] = "Iion";
            vtkFieldsWithVmIion.set(outI, new scalarField(Iion1D_));
            ++outI;
        }

        forAll(vtkNames, i)
        {
            vtkNamesWithVmIion[outI] = vtkNames[i];
            vtkFieldsWithVmIion.set(outI, new scalarField(vtkFields[i]));
            ++outI;
        }

        purkinjeModelIO::writeVTK
        (
            vtkDir,
            time().timeName(),
            time().timeIndex(),
            nodeLocations_,
            graph_.edgeNodeA,
            graph_.edgeNodeB,
            Vm1D_,
            Iion1D_,
            terminalNodes_,
            terminalSource_,
            false,
            vtkFieldsWithVmIion,
            vtkNamesWithVmIion
        );

        pvdTimes_.append(time().value());
        pvdFiles_.append(vtkFilename);

        purkinjeModelIO::writeVTKSeries
        (
            vtkDir/"purkinjeNetwork.vtk.series",
            pvdTimes_,
            pvdFiles_
        );
    }
}

} // End namespace Foam

// ************************************************************************* //
