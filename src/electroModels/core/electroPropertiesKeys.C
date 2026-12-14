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

#include "electroPropertiesKeys.H"
#include "dictionaryKeyCheck.H"
#include "torsoCoupling.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace
{

using namespace Foam;

// ODE integrator settings, flat in the block that selects the ionic model
const wordList odeKeys
({
    "solver", "absTol", "relTol", "maxSteps",
    "safeScale", "alphaInc", "alphaDec", "minScale", "maxScale",
    "ODESolver"
});

// Read by ionicModel from the block that selects it
const wordList ionicKeys
({
    "ionicModel", "tissue", "sex", "dimension", "ionicHeterogeneity",
    "ionicConstantOverrides", "outputVariables", "utilities",
    "initSampleCell", "batchedIntegrator", "batchedSubsteps",
    "batchedParallelCells", "batchedParallelMinCells",
    "storeBatchedAlgebraics"
});

// Myocardium tissue solvers (monodomainSolver, bidomainSolver, eikonalSolver)
const wordList tissueKeys
({
    "chi", "cm", "conductivity", "conductivitySource",
    "conductivityIntracellular", "conductivityExtracellular", "cellZone",
    "sealedHeartBoundary", "exposedFacesPatch", "solutionAlgorithm",
    "timeCouplingScheme", "activationThreshold", "externalStimulus",
    "singleCellStimulus", "verificationModel", "electrophysicsAdvanceScheme",
    "bathPredictorCorrector", "bathHeartPhiETrace",
    "phiERefPoint", "phiEReferenceValue",
    "conductionNetworkDomains", "domainCouplings", "c0",
    "eikonalAdvectionDiffusionApproach", "stimulusLocationMin",
    "stimulusLocationMax", "stimulusLocationMinList",
    "stimulusLocationMaxList", "useGraphPrePopulation",
    "eikonalConormalStabilisation", "ionicModels",
    "electroporation"
});

// Solvers that integrate a cell model in the myocardium
const wordList cellModelSolvers({"monodomainSolver", "bidomainSolver"});

// The electroporation sub-dictionary of a cell-model myocardium
const wordList electroporationKeys
({
    "alpha", "Vep", "N0", "q", "poreRadius", "poreConductivity",
    "membraneThickness", "w0", "n", "temperature", "currentFreeVm"
});

// The top-level torso block: the region outside the heart
const wordList torsoKeys
({
    "cellZones", "conductivityField", "interfaceConductivityInterpolation",
    "groundPatches", "surfaceCurrentPatches", "phiERefPoint",
    "phiEReferenceValue"
});

// Every ECG domain entry
const wordList ecgCommonKeys
({
    "ecgSolver", "electrodePositions", "verificationModel",
    "ecgVerificationModel", "writeEveryTimeStep"
});

// singleCellSolver, including its optional active-tension model
const wordList singleCellKeys
({
    "singleCellStimulus", "writeAfterTime", "writeFrequency",
    "verificationModel", "activeTensionModel", "constants", "initialStates",
    "couplingSignal", "preconditioningTime"
});

const wordList singleCellStimulusKeys
({
    "stim_start", "stim_period_S1", "stim_duration", "stim_amplitude",
    "nstim1", "stim_period_S2", "nstim2"
});


wordRes join(std::initializer_list<const wordList*> lists)
{
    label n = 0;
    for (const wordList* l : lists)
    {
        n += l->size();
    }

    wordRes result(n);
    n = 0;
    for (const wordList* l : lists)
    {
        for (const word& w : *l)
        {
            result[n++] = wordRe(w);
        }
    }

    return result;
}


wordRes keys(const wordList& names)
{
    return join({&names});
}


void checkSubDict
(
    const dictionary& dict,
    const word& name,
    const wordRes& allowed
)
{
    if (const dictionary* subPtr = dict.findDict(name))
    {
        dictionaryKeyCheck::checkKeys(*subPtr, allowed);
    }
}


void checkOutputVariables(const dictionary& coeffs)
{
    if (const dictionary* ovPtr = coeffs.findDict("outputVariables"))
    {
        dictionaryKeyCheck::checkKeys
        (
            *ovPtr,
            keys({"ionic", "activeTension"})
        );
        checkSubDict(*ovPtr, "ionic", keys({"export", "debug"}));
        checkSubDict(*ovPtr, "activeTension", keys({"export", "debug"}));
    }
}


void checkIonicHeterogeneity(const dictionary& coeffs)
{
    const dictionary* hetPtr = coeffs.findDict("ionicHeterogeneity");

    if (!hetPtr)
    {
        return;
    }

    dictionaryKeyCheck::checkKeys
    (
        *hetPtr,
        keys
        ({
            "mode", "field", "regions", "gradientAxes", "smoothing",
            "transitionMode", "transitionWidth"
        })
    );

    if (const dictionary* regionsPtr = hetPtr->findDict("regions"))
    {
        dictionaryKeyCheck::checkNamedBlocks
        (
            *regionsPtr,
            keys({"baseline", "cellZone", "range"})
        );
    }

    if (const dictionary* axesPtr = hetPtr->findDict("gradientAxes"))
    {
        dictionaryKeyCheck::checkNamedBlocks
        (
            *axesPtr,
            keys({"field", "beta", "scalingMin", "scalingMax", "variables"})
        );
    }
}


// The ionic model's own block and the blocks under it
void checkIonicBlock(const dictionary& coeffs)
{
    checkIonicHeterogeneity(coeffs);
    checkSubDict(coeffs, "singleCellStimulus", keys(singleCellStimulusKeys));
}


void checkConductionNetworks(const dictionary& networks)
{
    dictionaryKeyCheck::checkNamedBlocks
    (
        networks,
        keys({"conductionSystemDomain", "purkinjeGraphModelCoeffs"})
    );

    const wordList graphKeys
    ({
        "conductionSystemSolver", "graphFile", "chi", "cm",
        "purkinjeConductivity", "purkinjeFibreRadius", "purkinjeCV",
        "rootStimulus", "verificationModel",
        "activationVmThreshold", "apdNominal", "minimumDI90",
        "escapeInterval", "referenceConductance", "useEdgeConductance",
        "stimulus"
    });

    for (const entry& e : networks)
    {
        if (!e.isDict())
        {
            continue;
        }

        const dictionary* graphPtr =
            e.dict().findDict("purkinjeGraphModelCoeffs");

        if (!graphPtr)
        {
            continue;
        }

        dictionaryKeyCheck::checkKeys
        (
            *graphPtr,
            join({&graphKeys, &ionicKeys, &odeKeys})
        );

        checkIonicHeterogeneity(*graphPtr);

        // The network writes its outputs directly, without ionic{} or
        // activeTension{} groups
        checkSubDict(*graphPtr, "outputVariables", keys({"export", "debug"}));
        checkSubDict
        (
            *graphPtr,
            "rootStimulus",
            keys({"node", "startTime", "startTimeList", "duration", "intensity"})
        );
    }
}


// The keys of an ECG domain entry with ecgSolver ecgSolver, beyond
// ecgCommonKeys. torsoECG with torsoCoupling leadField reads Gi and Ge of a
// monodomainSolver heart from the entry.
wordList ecgSolverKeys
(
    const word& ecgSolver,
    const torsoCoupling::type coupling
)
{
    if (ecgSolver == "pseudoECG")
    {
        return wordList({"sigmaExtracellular", "sampling"});
    }

    if (ecgSolver == "eikonalECG")
    {
        return wordList
        ({
            "sigmaExtracellular", "sampling", "personalizedTemplates",
            "checkGradVm"
        });
    }

    if (coupling == torsoCoupling::type::leadField)
    {
        return wordList
        ({
            "conductivitySource", "conductivityIntracellular",
            "conductivityExtracellular"
        });
    }

    return wordList();
}


void checkECGDomains
(
    const dictionary& ecgDomains,
    const torsoCoupling::type coupling
)
{
    dictionaryKeyCheck::checkNamedBlocks
    (
        ecgDomains,
        wordRes({wordRe(".*", wordRe::REGEX)}),
        wordRes(),
        wordList({"electrodePositions"})
    );

    for (const entry& e : ecgDomains)
    {
        if
        (
            !e.isDict()
         || e.keyword() == "electrodePositions"
         || e.keyword().starts_with('_')
        )
        {
            continue;
        }

        const dictionary& ecgDict = e.dict();

        const word ecgSolver(ecgDict.get<word>("ecgSolver"));
        dictionaryKeyCheck::checkValue
        (
            ecgDict,
            "ecgSolver",
            ecgSolver,
            wordList({"pseudoECG", "eikonalECG", "torsoECG"})
        );

        const wordList modelKeys(ecgSolverKeys(ecgSolver, coupling));
        dictionaryKeyCheck::checkKeys
        (
            ecgDict, join({&ecgCommonKeys, &modelKeys})
        );

        checkSubDict(ecgDict, "sampling", keys({"start", "end", "deltaT"}));

        const dictionary* templatesPtr =
            ecgDict.findDict("personalizedTemplates");

        if (!templatesPtr)
        {
            continue;
        }

        dictionaryKeyCheck::checkKeys
        (
            *templatesPtr,
            keys
            ({
                "dt", "duration", "nBeats", "ionicModelConfig", "regionStates",
                "ionicModels"
            })
        );

        const wordList stimulusKey({"singleCellStimulus"});

        if
        (
            const dictionary* configPtr =
                templatesPtr->findDict("ionicModelConfig")
        )
        {
            dictionaryKeyCheck::checkKeys
            (
                *configPtr,
                join({&ionicKeys, &odeKeys, &stimulusKey})
            );
            checkIonicBlock(*configPtr);
        }
    }
}


//- Each ionicModels block: its cells, its ionic model and the blocks under it
void checkIonicModelBlocks(const dictionary& blocks)
{
    const wordList blockKeys({"cellZone", "field", "range"});

    dictionaryKeyCheck::checkNamedBlocks
    (
        blocks,
        join({&blockKeys, &ionicKeys, &odeKeys})
    );

    for (const entry& e : blocks)
    {
        if (e.isDict())
        {
            checkIonicBlock(e.dict());
            checkOutputVariables(e.dict());
        }
    }
}


void checkTissueCoeffs(const dictionary& coeffs)
{
    if (const dictionary* blocksPtr = coeffs.findDict("ionicModels"))
    {
        checkIonicModelBlocks(*blocksPtr);
    }

    checkSubDict
    (
        coeffs,
        "externalStimulus",
        keys
        ({
            "stimulusLocationMin", "stimulusLocationMax",
            "stimulusStartTime", "stimulusDuration", "stimulusIntensity",
            "stimulusLocationMinList", "stimulusLocationMaxList",
            "stimulusStartTimeList", "stimulusDurationList",
            "stimulusIntensityList"
        })
    );

    if (const dictionary* couplingsPtr = coeffs.findDict("domainCouplings"))
    {
        dictionaryKeyCheck::checkNamedBlocks
        (
            *couplingsPtr,
            keys
            ({
                "electroDomainCoupler", "conductionNetworkDomain",
                "couplingMode", "pvjRadius", "pvjDelay", "pvjKernel", "seedProfile",
                "pvjCouplingScheme", "rPvj", "debugCoupling",
                "verificationModel"
            })
        );
    }

    if
    (
        const dictionary* networksPtr =
            coeffs.findDict("conductionNetworkDomains")
    )
    {
        checkConductionNetworks(*networksPtr);
    }
}

} // End anonymous namespace


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

void Foam::electroPropertiesKeys::check
(
    const dictionary& electroProperties,
    const word& solverType
)
{
    // Coeffs blocks of solvers not selected may stay in the file
    wordRes topKeys(keys({"FoamFile", "myocardiumSolver"}));
    topKeys.append(wordRe(".*Coeffs", wordRe::REGEX));

    // The torso and the ECG belong to a tissue (myocardium) model
    if (solverType != "singleCellSolver")
    {
        topKeys.append(keys({"torso", "torsoCoupling", "ecgDomains"}));
    }

    dictionaryKeyCheck::checkKeys(electroProperties, topKeys);

    checkSubDict(electroProperties, "torso", keys(torsoKeys));

    if (const dictionary* ecgPtr = electroProperties.findDict("ecgDomains"))
    {
        checkECGDomains(*ecgPtr, torsoCoupling::read(electroProperties));
    }

    const dictionary& coeffs = electroProperties.subDict(solverType + "Coeffs");

    if (solverType == "singleCellSolver")
    {
        dictionaryKeyCheck::checkKeys
        (
            coeffs,
            join({&singleCellKeys, &ionicKeys, &odeKeys})
        );
    }
    else
    {
        dictionaryKeyCheck::checkKeys
        (
            coeffs,
            join({&tissueKeys, &ionicKeys, &odeKeys})
        );
        checkTissueCoeffs(coeffs);

        for (const word key : {"ionicModels", "electroporation"})
        {
            if (coeffs.found(key) && !cellModelSolvers.found(solverType))
            {
                FatalIOErrorInFunction(coeffs)
                    << key << " applies to " << cellModelSolvers
                    << "; " << solverType << " integrates no cell model."
                    << exit(FatalIOError);
            }
        }

        checkSubDict(coeffs, "electroporation", keys(electroporationKeys));
    }

    checkIonicBlock(coeffs);
    checkOutputVariables(coeffs);
}


const Foam::dictionary& Foam::electroPropertiesKeys::myocardiumCoeffs
(
    const dictionary& electroProperties
)
{
    return electroProperties.subDict
    (
        electroProperties.get<word>("myocardiumSolver") + "Coeffs"
    );
}


// ************************************************************************* //
