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

#include "electroDictionaryKeys.H"
#include "activeTensionKeys.H"
#include "dictionaryKeyCheck.H"
#include "DynamicList.H"
#include "FlatOutput.H"

#include <functional>
#include <string>

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

const Foam::word Foam::electroDictionaryKeys::rootFile("electroProperties");
const Foam::word Foam::electroDictionaryKeys::myocardiumFile
(
    "myocardiumProperties"
);
const Foam::word Foam::electroDictionaryKeys::ionicFile("ionicProperties");
const Foam::word Foam::electroDictionaryKeys::conductionSystemFile
(
    "conductionSystemProperties"
);
const Foam::word Foam::electroDictionaryKeys::torsoFile("torsoProperties");
const Foam::word Foam::electroDictionaryKeys::ecgFile("ecgProperties");
const Foam::word Foam::electroDictionaryKeys::activeTensionFile
(
    "activeTensionProperties"
);


namespace
{

using namespace Foam;

const wordList header({"FoamFile"});

// electroProperties of a tissue solver: every key is required
const wordList tissueRootKeys
({
    "myocardiumSolver", "torsoCoupling", "conductionSystem", "ecg"
});

// electroProperties of singleCellSolver: every key is required
const wordList singleCellRootKeys({"myocardiumSolver", "activeTension"});

// ODE integrator settings, beside the cell model they integrate
const wordList odeKeys
({
    "solver", "absTol", "relTol", "maxSteps",
    "safeScale", "alphaInc", "alphaDec", "minScale", "maxScale",
    "ODESolver"
});

// A cell model: ionicProperties and the ionic block of a network
const wordList ionicKeys
({
    "ionicModel", "tissue", "sex", "dimension", "ionicHeterogeneity",
    "ionicConstantOverrides", "outputVariables", "utilities",
    "initSampleCell", "batchedIntegrator", "batchedSubsteps",
    "batchedParallelCells", "batchedParallelMinCells",
    "storeBatchedAlgebraics"
});

// myocardiumProperties of every tissue solver: mesh subset, conductivity
// source, verifier and advance scheme
const wordList tissueKeys
({
    "chi", "cm", "conductivitySource", "cellZone", "exposedFacesPatch",
    "sealedHeartBoundary", "verificationModel", "electrophysicsAdvanceScheme",
    "bathPredictorCorrector"
});

// What monodomainSolver and bidomainSolver add: the reaction-diffusion
// myocardium and its cell model's stimulus, accepted only when inactive
const wordList reactionDiffusionKeys
({
    "solutionAlgorithm", "timeCouplingScheme", "activationThreshold",
    "externalStimulus", "singleCellStimulus"
});

// What monodomainSolver adds; Gi and Ge only for the lead-field conductor
const wordList monodomainKeys
({
    "conductivity", "conductivityIntracellular", "conductivityExtracellular"
});

const wordList bidomainKeys
({
    "conductivityIntracellular", "conductivityExtracellular",
    "bathHeartPhiETrace", "phiERefPoint", "phiEReferenceValue"
});

// What eikonalSolver adds; ionicHeterogeneity is the region map of its
// templates
const wordList eikonalKeys
({
    "conductivity", "c0", "eikonalAdvectionDiffusionApproach",
    "stimulusLocationMin", "stimulusLocationMax", "stimulusLocationMinList",
    "stimulusLocationMaxList", "useGraphPrePopulation",
    "eikonalConormalStabilisation", "ionicHeterogeneity"
});

// myocardiumProperties of singleCellSolver
const wordList singleCellKeys
({
    "singleCellStimulus", "writeAfterTime", "writeFrequency",
    "verificationModel"
});

// Keys a myocardium solver reads only with one torsoCoupling
const wordList leadFieldConductivityKeys
({
    "conductivityIntracellular", "conductivityExtracellular"
});

const wordList singleCellStimulusKeys
({
    "stim_start", "stim_period_S1", "stim_duration", "stim_amplitude",
    "nstim1", "stim_period_S2", "nstim2"
});

// An entry of conductionSystemProperties, read by its domain whatever its
// conductionSystemSolver
const wordList networkKeys
({
    "conductionSystemDomain", "conductionSystemSolver", "graphFile", "chi",
    "cm", "purkinjeConductivity", "purkinjeFibreRadius", "rootStimulus",
    "verificationModel", "outputVariables", "coupling"
});

// What monodomain1DSolver adds: its cell model in ionic, required
const wordList monodomain1DKeys({"ionic", "activationVmThreshold"});

// What eikonalSolver1D adds
const wordList eikonal1DKeys
({
    "purkinjeCV", "useEdgeConductance", "referenceConductance", "vm1DRest"
});

// What restitutionEikonalSolver1D adds; stimulus is read to be rejected
const wordList restitutionEikonal1DKeys
({
    "apdNominal", "minimumDI90", "escapeInterval", "useEdgeConductance",
    "referenceConductance", "vm1DRest", "stimulus"
});

const wordList conductionSystemSolvers
({
    "monodomain1DSolver", "eikonalSolver1D", "restitutionEikonalSolver1D"
});

// The coupling block of a network, read by every PVJ coupler
const wordList couplingKeys
({
    "electroDomainCoupler", "couplingMode", "pvjRadius", "pvjDelay",
    "pvjKernel", "verificationModel"
});

// What reactionDiffusionPvjCoupler adds; seedProfile is read to be rejected
const wordList reactionDiffusionCouplerKeys
({
    "rPvj", "pvjCouplingScheme", "debugCoupling", "seedProfile"
});

// What eikonalPvjCoupler adds
const wordList eikonalCouplerKeys({"seedProfile"});

// What eikonalMonodomainPvjCoupler adds; seedProfile is read to be rejected
const wordList eikonalMonodomainCouplerKeys
({
    "rPvj", "pvjCouplingScheme", "seedProfile"
});

const wordList electroDomainCouplers
({
    "reactionDiffusionPvjCoupler", "eikonalPvjCoupler",
    "eikonalMonodomainPvjCoupler"
});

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

// The keys an ecgSolver adds to an ECG domain entry, of every ecgSolver
const wordList ecgModelKeys
({
    "sigmaExtracellular", "sampling", "personalizedTemplates",
    "checkGradVm"
});

// Blocks that are a file of their own
const wordList torsoBlocks({"torso"});
const wordList ecgBlocks({"ecgDomains"});


// The words of lists, each once
wordList join(std::initializer_list<const wordList*> lists)
{
    DynamicList<word> result;

    for (const wordList* l : lists)
    {
        for (const word& w : *l)
        {
            if (!result.found(w))
            {
                result.append(w);
            }
        }
    }

    return wordList(std::move(result));
}


wordRes keys(const wordList& names)
{
    wordRes result(names.size());
    forAll(names, i)
    {
        result[i] = wordRe(names[i]);
    }

    return result;
}


// The place a keyword that a table rejects belongs in, or empty
typedef std::function<std::string(const word&)> homeFunction;


// Stop on a keyword outside names, reporting the file it belongs in
void checkKeys
(
    const dictionary& dict,
    const wordList& names,
    const homeFunction& homeOf
)
{
    DynamicList<word> unknown;
    bool hasHome = false;

    for (const entry& e : dict)
    {
        const word& key = e.keyword();

        if (key.starts_with('_') || names.found(key))
        {
            continue;
        }

        unknown.append(key);
        hasHome = hasHome || !homeOf(key).empty();
    }

    if (unknown.empty())
    {
        return;
    }

    if (!hasHome)
    {
        dictionaryKeyCheck::checkKeys(dict, keys(names));
        return;
    }

    wordList valid(names);
    Foam::sort(valid);

    FatalIOErrorInFunction(dict)
        << "Unknown keyword" << (unknown.size() > 1 ? "s" : "")
        << " in dictionary " << dict.relativeName() << ':' << nl;

    for (const word& key : unknown)
    {
        FatalIOError << "    '" << key << "'";

        const std::string home(homeOf(key));

        if (!home.empty())
        {
            FatalIOError << ": " << home.c_str();
        }
        else
        {
            const word suggestion
            (
                dictionaryKeyCheck::closestMatch(key, valid)
            );

            if (!suggestion.empty())
            {
                FatalIOError << ", did you mean '" << suggestion << "'?";
            }
        }

        FatalIOError << nl;
    }

    FatalIOError
        << nl << "Valid keywords are " << flatOutput(valid)
        << nl << "Keywords starting with '_' are case variables and are "
        << "always accepted." << exit(FatalIOError);
}


// The files other than file that accept a keyword, as its home
homeFunction fileHome(const word& file, const fileName& directory)
{
    return [=](const word& key) -> std::string
    {
        const wordList files(electroDictionaryKeys::fileOf(key, file));

        if (files.empty())
        {
            return std::string();
        }

        std::string home(key + " belongs in ");

        forAll(files, i)
        {
            if (i)
            {
                home += " or ";
            }

            // activeTensionProperties is in the case constant directory
            home +=
                (
                    files[i] == electroDictionaryKeys::activeTensionFile
                  ? fileName("constant")
                  : directory
                )/files[i];
        }

        return home;
    };
}


// The keys of myocardiumProperties that myocardiumSolver reads
wordList myocardiumKeysOf(const word& myocardiumSolver)
{
    if (myocardiumSolver == "singleCellSolver")
    {
        return singleCellKeys;
    }

    if (myocardiumSolver == "monodomainSolver")
    {
        return join({&tissueKeys, &reactionDiffusionKeys, &monodomainKeys});
    }

    if (myocardiumSolver == "bidomainSolver")
    {
        return join({&tissueKeys, &reactionDiffusionKeys, &bidomainKeys});
    }

    return join({&tissueKeys, &eikonalKeys});
}


// The keys of a network entry that conductionSystemSolver reads; every
// solver's for an unknown one, which its selector rejects
wordList networkKeysOf(const word& conductionSystemSolver)
{
    if (conductionSystemSolver == "monodomain1DSolver")
    {
        return join({&networkKeys, &monodomain1DKeys});
    }

    if (conductionSystemSolver == "eikonalSolver1D")
    {
        return join({&networkKeys, &eikonal1DKeys});
    }

    if (conductionSystemSolver == "restitutionEikonalSolver1D")
    {
        return join({&networkKeys, &restitutionEikonal1DKeys});
    }

    return join
    ({
        &networkKeys, &monodomain1DKeys, &eikonal1DKeys,
        &restitutionEikonal1DKeys
    });
}


// The keys of a coupling block that electroDomainCoupler reads; every
// coupler's for an unknown one, which its selector rejects
wordList couplingKeysOf(const word& electroDomainCoupler)
{
    if (electroDomainCoupler == "reactionDiffusionPvjCoupler")
    {
        return join({&couplingKeys, &reactionDiffusionCouplerKeys});
    }

    if (electroDomainCoupler == "eikonalPvjCoupler")
    {
        return join({&couplingKeys, &eikonalCouplerKeys});
    }

    if (electroDomainCoupler == "eikonalMonodomainPvjCoupler")
    {
        return join({&couplingKeys, &eikonalMonodomainCouplerKeys});
    }

    return join
    ({
        &couplingKeys, &reactionDiffusionCouplerKeys, &eikonalCouplerKeys,
        &eikonalMonodomainCouplerKeys
    });
}


// "not read by <selector> <model> (read by ...)" when other models read key
std::string otherReaders
(
    const word& key,
    const word& selector,
    const word& model,
    const wordList& models,
    wordList (*keysOf)(const word&)
)
{
    DynamicList<word> readers;

    for (const word& other : models)
    {
        if (other != model && keysOf(other).found(key))
        {
            readers.append(other);
        }
    }

    if (readers.empty())
    {
        return std::string();
    }

    std::string note("not read by " + selector + ' ' + model + " (read by ");

    forAll(readers, i)
    {
        note += (i ? ", " : "") + readers[i];
    }

    return note + ')';
}


// Both notes, separated when both are given
std::string either(const std::string& a, const std::string& b)
{
    return a.empty() ? b : b.empty() ? a : a + "; " + b;
}


// Fatal if dict sets key, which model reads only with torsoCoupling required
void checkCouplingKey
(
    const dictionary& dict,
    const word& key,
    const word& model,
    const torsoCoupling::type required,
    const torsoCoupling::type coupling,
    const char* use
)
{
    if (coupling != required && dict.found(key, keyType::LITERAL))
    {
        FatalIOErrorInFunction(dict)
            << key << " is read by " << model << " only with torsoCoupling "
            << torsoCoupling::name(required) << ", for " << use
            << "; electroProperties sets torsoCoupling "
            << torsoCoupling::name(coupling) << '.'
            << exit(FatalIOError);
    }
}


void checkSubDict
(
    const dictionary& dict,
    const word& name,
    const wordList& allowed
)
{
    if (const dictionary* subPtr = dict.findDict(name))
    {
        dictionaryKeyCheck::checkKeys(*subPtr, keys(allowed));
    }
}


// The outputs of a cell model, an active-tension model or a network
void checkOutputVariables(const dictionary& dict)
{
    checkSubDict(dict, "outputVariables", wordList({"export", "debug"}));
}


void checkIonicHeterogeneity(const dictionary& dict)
{
    const dictionary* hetPtr = dict.findDict("ionicHeterogeneity");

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


// A network entry of conductionSystemProperties with its sub-dictionaries,
// by its conductionSystemSolver and electroDomainCoupler
void checkNetwork(const dictionary& network)
{
    const wordList cellModelKeys(join({&ionicKeys, &odeKeys}));

    const word solver
    (
        network.getOrDefault<word>
        (
            "conductionSystemSolver", "monodomain1DSolver"
        )
    );
    const wordList solverKeys(networkKeysOf(solver));
    const bool cellModel = solverKeys.found("ionic");

    checkKeys
    (
        network,
        solverKeys,
        [&](const word& key) -> std::string
        {
            if
            (
                !cellModel
             && (key == "ionic" || cellModelKeys.found(key))
            )
            {
                return
                    "conductionSystemSolver " + solver
                  + " integrates no cell model";
            }

            if (cellModelKeys.found(key))
            {
                return
                    key + " belongs in the ionic sub-dictionary of "
                  + network.dictName();
            }

            if (couplingKeysOf(word::null).found(key))
            {
                return
                    key + " belongs in the coupling sub-dictionary of "
                  + network.dictName();
            }

            return otherReaders
            (
                key, "conductionSystemSolver", solver,
                conductionSystemSolvers, networkKeysOf
            );
        }
    );

    checkOutputVariables(network);
    checkSubDict
    (
        network,
        "rootStimulus",
        wordList({"node", "startTime", "startTimeList", "duration", "intensity"})
    );

    if (const dictionary* ionicPtr = network.findDict("ionic"))
    {
        // The network writes its outputs itself
        wordList networkIonicKeys(cellModelKeys.size() - 1);
        label n = 0;
        for (const word& key : cellModelKeys)
        {
            if (key != "outputVariables")
            {
                networkIonicKeys[n++] = key;
            }
        }

        checkKeys
        (
            *ionicPtr,
            networkIonicKeys,
            [&](const word& key) -> std::string
            {
                if (key == "outputVariables")
                {
                    return
                        key + " belongs in the network entry "
                      + network.dictName() + ", beside ionic";
                }

                return std::string();
            }
        );

        checkIonicHeterogeneity(*ionicPtr);
    }

    if (const dictionary* couplingPtr = network.findDict("coupling"))
    {
        const word coupler
        (
            couplingPtr->getOrDefault<word>("electroDomainCoupler", word::null)
        );

        checkKeys
        (
            *couplingPtr,
            couplingKeysOf(coupler),
            [&](const word& key) -> std::string
            {
                return otherReaders
                (
                    key, "electroDomainCoupler", coupler,
                    electroDomainCouplers, couplingKeysOf
                );
            }
        );
    }
}


// The keys ecgSolver adds; torsoECG reads Gi and Ge of myocardiumProperties
wordList ecgSolverKeys(const word& ecgSolver)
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

    return wordList();
}

} // End anonymous namespace


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

const Foam::wordList& Foam::electroDictionaryKeys::myocardiumSolvers()
{
    static const wordList names
    ({
        "singleCellSolver", "monodomainSolver", "bidomainSolver",
        "eikonalSolver"
    });

    return names;
}


bool Foam::electroDictionaryKeys::tissueSolver(const word& myocardiumSolver)
{
    return myocardiumSolver != "singleCellSolver";
}


bool Foam::electroDictionaryKeys::integratesCellModel
(
    const word& myocardiumSolver
)
{
    return myocardiumSolver != "eikonalSolver";
}


void Foam::electroDictionaryKeys::checkRoot
(
    const dictionary& root,
    const word& myocardiumSolver,
    const fileName& directory
)
{
    const bool tissue = tissueSolver(myocardiumSolver);

    for (const word& key : (tissue ? singleCellRootKeys : tissueRootKeys))
    {
        if (key == "myocardiumSolver" || !root.found(key))
        {
            continue;
        }

        if (tissue)
        {
            FatalIOErrorInFunction(root)
                << key << " applies to myocardiumSolver singleCellSolver; "
                << "myocardiumSolver is " << myocardiumSolver
                << ", whose electroProperties holds "
                << flatOutput(tissueRootKeys)
                << ". In electromechanics the active tension is read from "
                << "constant/" << activeTensionFile << '.'
                << exit(FatalIOError);
        }

        FatalIOErrorInFunction(root)
            << key << " applies to tissue myocardium solvers "
            << "(monodomainSolver, bidomainSolver, eikonalSolver); "
            << "myocardiumSolver is " << myocardiumSolver
            << ", whose electroProperties holds "
            << flatOutput(singleCellRootKeys) << '.'
            << exit(FatalIOError);
    }

    checkKeys
    (
        root,
        join({&header, tissue ? &tissueRootKeys : &singleCellRootKeys}),
        fileHome(rootFile, directory)
    );
}


void Foam::electroDictionaryKeys::checkMyocardium
(
    const dictionary& myocardium,
    const word& myocardiumSolver,
    const torsoCoupling::type coupling,
    const fileName& directory
)
{
    const homeFunction files(fileHome(myocardiumFile, directory));
    const bool cellModel = integratesCellModel(myocardiumSolver);

    if (tissueSolver(myocardiumSolver))
    {
        checkCouplingKey
        (
            myocardium, "bathPredictorCorrector", myocardiumSolver,
            torsoCoupling::type::bath, coupling,
            "the predictor-corrector coupling of the heart and bath phiE"
        );
    }

    if (myocardiumSolver == "monodomainSolver")
    {
        for (const word& key : leadFieldConductivityKeys)
        {
            checkCouplingKey
            (
                myocardium, key, myocardiumSolver,
                torsoCoupling::type::leadField, coupling,
                "the lead fields of a torsoECG domain, with conductivity "
                "= Gi (Gi+Ge)^-1 Ge"
            );
        }
    }

    const wordList solverKeys(myocardiumKeysOf(myocardiumSolver));

    checkKeys
    (
        myocardium,
        join({&header, &solverKeys}),
        [&](const word& key) -> std::string
        {
            if (!cellModel && (ionicKeys.found(key) || odeKeys.found(key)))
            {
                return myocardiumSolver + " integrates no cell model";
            }

            return either
            (
                otherReaders
                (
                    key, "myocardiumSolver", myocardiumSolver,
                    myocardiumSolvers(), myocardiumKeysOf
                ),
                files(key)
            );
        }
    );

    checkSubDict(myocardium, "singleCellStimulus", singleCellStimulusKeys);

    if (!tissueSolver(myocardiumSolver))
    {
        return;
    }

    if (!cellModel)
    {
        checkIonicHeterogeneity(myocardium);
    }

    checkSubDict
    (
        myocardium,
        "externalStimulus",
        wordList
        ({
            "stimulusLocationMin", "stimulusLocationMax",
            "stimulusStartTime", "stimulusDuration", "stimulusIntensity",
            "stimulusLocationMinList", "stimulusLocationMaxList",
            "stimulusStartTimeList", "stimulusDurationList",
            "stimulusIntensityList"
        })
    );
}


void Foam::electroDictionaryKeys::checkIonic
(
    const dictionary& ionic,
    const fileName& directory
)
{
    checkKeys
    (
        ionic,
        join({&header, &ionicKeys, &odeKeys}),
        fileHome(ionicFile, directory)
    );
    checkIonicHeterogeneity(ionic);
    checkOutputVariables(ionic);
}


void Foam::electroDictionaryKeys::checkConductionSystem
(
    const dictionary& conductionSystem,
    const fileName&
)
{
    dictionaryKeyCheck::checkNamedBlocks
    (
        conductionSystem,
        wordRes({wordRe(".*", wordRe::REGEX)}),
        wordRes(),
        header
    );

    for (const entry& e : conductionSystem)
    {
        if
        (
            !e.isDict()
         || header.found(e.keyword())
         || e.keyword().starts_with('_')
        )
        {
            continue;
        }

        checkNetwork(e.dict());
    }
}


void Foam::electroDictionaryKeys::checkTorso
(
    const dictionary& torso,
    const fileName& directory
)
{
    checkKeys
    (
        torso,
        join({&header, &torsoKeys}),
        fileHome(torsoFile, directory)
    );

    // Ground patches fix the constant of phiE: no cell is pinned
    const dictionary* groundPtr = torso.findDict("groundPatches");

    if (groundPtr && !groundPtr->empty())
    {
        for (const word& key : {"phiERefPoint", "phiEReferenceValue"})
        {
            if (torso.found(key, keyType::LITERAL))
            {
                FatalIOErrorInFunction(torso)
                    << key << " is read only without groundPatches: the "
                    << "ground patches " << groundPtr->toc()
                    << " fix the constant of phiE and no cell is pinned. "
                    << "Remove " << key << " from "
                    << (directory/torsoFile).c_str() << '.'
                    << exit(FatalIOError);
            }
        }
    }
}


void Foam::electroDictionaryKeys::checkEcg
(
    const dictionary& ecg,
    const fileName& directory
)
{
    dictionaryKeyCheck::checkNamedBlocks
    (
        ecg,
        wordRes({wordRe(".*", wordRe::REGEX)}),
        wordRes(),
        wordList({"FoamFile", "electrodePositions"})
    );

    for (const entry& e : ecg)
    {
        if
        (
            !e.isDict()
         || header.found(e.keyword())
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

        const wordList modelKeys(ecgSolverKeys(ecgSolver));
        checkKeys
        (
            ecgDict,
            join({&ecgCommonKeys, &modelKeys}),
            fileHome(ecgFile, directory)
        );

        checkSubDict(ecgDict, "sampling", wordList({"start", "end", "deltaT"}));

        const dictionary* templatesPtr =
            ecgDict.findDict("personalizedTemplates");

        if (!templatesPtr)
        {
            continue;
        }

        checkSubDict
        (
            ecgDict,
            "personalizedTemplates",
            wordList
            ({
                "dt", "duration", "nBeats", "ionicModelConfig", "regionStates"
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
                keys(join({&ionicKeys, &odeKeys, &stimulusKey}))
            );
            checkIonicHeterogeneity(*configPtr);
            checkSubDict
            (
                *configPtr, "singleCellStimulus", singleCellStimulusKeys
            );
        }
    }
}


void Foam::electroDictionaryKeys::checkActiveTension
(
    const dictionary& activeTension,
    const fileName& directory
)
{
    checkKeys
    (
        activeTension,
        join({&header, &activeTensionKeys::keys()}),
        fileHome(activeTensionFile, directory)
    );
    activeTensionKeys::checkBlocks(activeTension);
}


Foam::wordList Foam::electroDictionaryKeys::fileOf
(
    const word& keyword,
    const word& file
)
{
    DynamicList<word> files;

    const auto add = [&](const word& name, const bool holds)
    {
        if (holds && name != file)
        {
            files.append(name);
        }
    };

    // The block of a myocardium solver, e.g. monodomainSolverCoeffs
    bool solverBlock = false;
    for (const word& solver : myocardiumSolvers())
    {
        solverBlock = solverBlock || keyword == solver + "Coeffs";
    }

    add
    (
        rootFile,
        tissueRootKeys.found(keyword) || singleCellRootKeys.found(keyword)
    );
    bool myocardiumKey = solverBlock;
    for (const word& solver : myocardiumSolvers())
    {
        myocardiumKey =
            myocardiumKey || myocardiumKeysOf(solver).found(keyword);
    }

    add(myocardiumFile, myocardiumKey);
    add(ionicFile, ionicKeys.found(keyword) || odeKeys.found(keyword));
    add
    (
        conductionSystemFile,
        networkKeysOf(word::null).found(keyword)
     || couplingKeysOf(word::null).found(keyword)
    );
    add(torsoFile, torsoKeys.found(keyword) || torsoBlocks.found(keyword));
    add
    (
        ecgFile,
        ecgCommonKeys.found(keyword) || ecgModelKeys.found(keyword)
     || ecgBlocks.found(keyword)
    );
    add(activeTensionFile, activeTensionKeys::keys().found(keyword));

    return wordList(std::move(files));
}


// ************************************************************************* //
