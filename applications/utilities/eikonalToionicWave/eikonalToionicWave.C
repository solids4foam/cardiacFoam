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

Application
    eikonalToionicWave

Description
    Writes the voltage wave of a steady eikonal run as OpenFOAM time
    directories, for ParaView or any tool that reads a time series.

    An eikonal run ends with the activation time tau of every cell. A cell
    activated at tau follows the action-potential template of its region at
    t - tau. This utility reads the converged activationTime, builds the
    templates from the personalizedTemplates dictionary of an ECG domain in
    constant/ecgProperties (the ones eikonalECG uses, weighted by the
    ionicHeterogeneity of myocardiumProperties), and writes Vm (V) and
    Cai (mM) at t = tStart, tStart + dt, tStart + 2 dt, ...

    The series goes to its own case folder, <case>/wave by default, whose
    mesh is a link to the case's mesh. It opens in ParaView as wave/wave.foam.
    The solver's own time directories hold the pseudo-time of the steady
    solve and are not touched.

    The time step is compared with each template's sample step and upstroke
    time, and the size of the series is printed before anything is written.

Usage
    eikonalToionicWave -dt <s> [options]

    Options:
      -dt <s>            Output interval (required)
      -tStart <s>        First output time (default 0)
      -tEnd <s>          Last output time (default: sampling.end of the ECG
                         domain, else the latest activation plus the template
                         duration)
      -time <t>          Time directory holding activationTime
                         (default: the latest; with a range, its last)
      -ecgDomain <name>  ECG domain whose personalizedTemplates are used
                         (default: the first with personalizedTemplates)
      -ionicModel <name> Only this block of the templates' ionicModels;
                         cells of the other blocks are NaN
      -fields '(Vm Cai)' Fields to write (default: Vm, Cai when a template
                         has it, Ta with -activeTension)
      -output <dir>      Case folder, relative to the case (default wave)
      -ascii             Write ascii instead of binary
      -overwrite         Remove the time directories the output folder holds

Author
    Simao Nieto de Castro, UCD.
\*---------------------------------------------------------------------------*/

#include "argList.H"
#include "timeSelector.H"
#include "Time.H"
#include "fvMesh.H"
#include "volFields.H"
#include "IOdictionary.H"
#include "OFstream.H"
#include "OSspecific.H"
#include "dimVoltage.H"
#include "electroDictionaries.H"
#include "ionicTemplates.H"
#include "ionicHeterogeneity.H"
#include "compositeIonicModel.H"
#include "activeTensionModel.H"
#include "electromechanicalSignalProvider.H"

#include <sys/statvfs.h>
#include <limits>
#include <cmath>

using namespace Foam;

namespace
{

const scalar noValue = std::numeric_limits<scalar>::quiet_NaN();


//- Template of one region, as chosen for the output
struct waveTemplate
{
    word name;
    const ionicTemplates::DynamicTemplate* tpl;
    const scalarField* weight;
};


//- Region names of an ionicHeterogeneity, in the order of its templates
wordList regionNames(const dictionary& hetDict)
{
    wordList names;
    const word mode(hetDict.get<word>("mode"));
    const dictionary& regionsDict = hetDict.subDict("regions");

    if (mode == "namedRegions")
    {
        const auto regions =
            ionicHeterogeneity::parseNamedFieldRegions(regionsDict);

        for (const auto& r : regions)
        {
            names.push_back(r.name);
        }
    }
    else
    {
        const auto regions =
            ionicHeterogeneity::parseNamedCellZoneRegions(regionsDict);

        for (const auto& r : regions)
        {
            names.push_back(r.name);
        }
    }

    return names;
}


void writeDictHeader(Ostream& os, const word& object)
{
    os  << "FoamFile\n{\n"
        << "    version     2.0;\n"
        << "    format      ascii;\n"
        << "    class       dictionary;\n"
        << "    location    \"system\";\n"
        << "    object      " << object << ";\n}\n\n";
}


//- Case folder of the output: the mesh is linked, not copied
void makeWaveCase
(
    const fileName& waveDir,
    const fileName& output,
    const scalar tStart,
    const scalar tEnd,
    const scalar dt
)
{
    mkDir(waveDir/"constant");
    mkDir(waveDir/"system");

    string up;
    for (label i = 0; i <= output.components().size(); ++i)
    {
        up += "../";
    }

    if (!isDir(waveDir/"constant"/"polyMesh"))
    {
        ln(fileName(up + "constant/polyMesh"), waveDir/"constant"/"polyMesh");
    }

    {
        OFstream os(waveDir/"system"/"controlDict");
        writeDictHeader(os, "controlDict");
        os  << "startFrom       startTime;\n"
            << "startTime       " << tStart << ";\n"
            << "stopAt          endTime;\n"
            << "endTime         " << tEnd << ";\n"
            << "deltaT          " << dt << ";\n"
            << "writeControl    runTime;\n"
            << "writeInterval   " << dt << ";\n"
            << "timeFormat      general;\n"
            << "timePrecision   6;\n";
    }

    // An fvMesh reads both; nothing is solved in this case
    {
        OFstream os(waveDir/"system"/"fvSchemes");
        writeDictHeader(os, "fvSchemes");
        os  << "ddtSchemes { default none; }\n"
            << "gradSchemes { default none; }\n"
            << "divSchemes { default none; }\n"
            << "laplacianSchemes { default none; }\n"
            << "interpolationSchemes { default linear; }\n"
            << "snGradSchemes { default corrected; }\n";
    }
    {
        OFstream os(waveDir/"system"/"fvSolution");
        writeDictHeader(os, "fvSolution");
        os  << "solvers {}\n";
    }

    OFstream marker(waveDir/(output.name() + ".foam"));
}


//- Free space, in bytes, of the file system holding path
scalar freeBytes(const fileName& path)
{
    struct statvfs fs;
    if (statvfs(path.c_str(), &fs) != 0)
    {
        return GREAT;
    }
    return scalar(fs.f_bavail)*scalar(fs.f_frsize);
}


//- Times of the 10 % and 90 % levels of the upstroke, at time zero
bool upstrokeTimes
(
    const ionicTemplates::DynamicTemplate& tpl,
    scalar& t10,
    scalar& t90
)
{
    const scalarField& s = tpl.times;
    const scalarField& v = tpl.valuesMv;

    const scalar rest = v[0];
    const scalar peak = max(v);
    const scalar lo = rest + 0.1*(peak - rest);
    const scalar hi = rest + 0.9*(peak - rest);

    label k0 = 0;
    while (k0 < s.size() - 1 && s[k0] < 0)
    {
        ++k0;
    }

    label k = k0;
    while (k > 0 && v[k] > lo)
    {
        --k;
    }
    if (v[k] > lo)
    {
        return false;
    }
    t10 = s[k] + (lo - v[k])/max(v[k + 1] - v[k], SMALL)*(s[k + 1] - s[k]);

    k = k0;
    while (k < s.size() - 1 && v[k] < hi)
    {
        ++k;
    }
    if (k == 0 || v[k] < hi)
    {
        return false;
    }
    t90 =
        s[k - 1]
      + (hi - v[k - 1])/max(v[k] - v[k - 1], SMALL)*(s[k] - s[k - 1]);

    return t90 > t10;
}


//- Compare the time step with what each template resolves
void checkTimeStep
(
    const List<waveTemplate>& templates,
    const scalar dt
)
{
    Info<< nl << "Time step " << dt*1e3 << " ms against the templates:"
        << endl;

    for (const waveTemplate& wt : templates)
    {
        const scalar step = wt.tpl->times[1] - wt.tpl->times[0];
        scalar t10 = 0, t90 = 0;

        if (!upstrokeTimes(*wt.tpl, t10, t90))
        {
            Info<< "  " << wt.name << ": template step " << step*1e3
                << " ms, upstroke not found" << endl;
            continue;
        }

        const scalar rise = t90 - t10;
        Info<< "  " << wt.name << ": template step " << step*1e3
            << " ms, upstroke 10-90 % in " << rise*1e3 << " ms, "
            << rise/dt << " time steps" << endl;

        if (dt < step)
        {
            WarningInFunction
                << "dt " << dt << " s is below the template step " << step
                << " s of " << wt.name << ": the template is linear between "
                << "its samples, so a smaller dt adds no detail."
                << endl;
        }
        if (dt > rise)
        {
            WarningInFunction
                << "dt " << dt << " s is longer than the upstroke of "
                << wt.name << " (" << rise << " s): a cell goes from rest to "
                << "the plateau between two frames, so the front shows as a "
                << "band as wide as it travels in dt." << endl;
        }
    }
}


//- Value of one signal in a cell, NaN where no chosen template has weight
scalar waveValue
(
    const List<waveTemplate>& templates,
    const List<const scalarField*>& series,
    const label celli,
    const scalar tau,
    const scalar t
)
{
    const scalar localTime = tau < 0 ? -GREAT : t - tau;

    scalar value = 0;
    scalar weightSum = 0;
    forAll(templates, j)
    {
        const scalar w = (*templates[j].weight)[celli];
        if (w == 0)
        {
            continue;
        }
        const scalarField& values = *series[j];
        if (values.empty())
        {
            return noValue;
        }
        value +=
            w
           *ionicTemplates::evaluateTemplate
            (
                localTime,
                templates[j].tpl->times.cdata(),
                values.cdata(),
                values.size()
            );
        weightSum += w;
    }
    return weightSum > 0 ? value : noValue;
}


//- Vm and Cai of template i at the time s, which the caller advances
class templateDrive
:
    public ElectromechanicalSignalProvider
{
    const List<waveTemplate>& templates_;
    const scalar& s_;

public:

    templateDrive(const List<waveTemplate>& templates, const scalar& s)
    :
        templates_(templates),
        s_(s)
    {}

    virtual bool hasSignal(const CouplingSignal sig) const override
    {
        if (sig == CouplingSignal::VM)
        {
            return true;
        }
        for (const waveTemplate& wt : templates_)
        {
            if (wt.tpl->valuesCai.empty())
            {
                return false;
            }
        }
        return true;
    }

    virtual scalar signal
    (
        const label i,
        const CouplingSignal sig
    ) const override
    {
        const ionicTemplates::DynamicTemplate& tpl = *templates_[i].tpl;
        const scalarField& values =
            sig == CouplingSignal::CAI ? tpl.valuesCai : tpl.valuesMv;
        return
            ionicTemplates::evaluateTemplate
            (
                s_, tpl.times.cdata(), values.cdata(), values.size()
            );
    }
};


//- Isometric active tension (Pa) of each template; empty without needed Cai
List<scalarField> activeTensionTables
(
    const List<waveTemplate>& all,
    const word& modelName,
    const scalar TaScale,
    const scalar TaDt
)
{
    dictionary odeDict;
    odeDict.add("solver", word("RKF45"));
    odeDict.add("absTol", scalar(1e-8));
    odeDict.add("relTol", scalar(1e-6));

    dictionary modelDict;
    modelDict.add("activeTensionModel", modelName);
    modelDict.add("ODESolver", odeDict);

    const bool needCai =
        activeTensionModel::New(modelDict, 1)->requirements().needCai;

    // The templates that can drive the model
    List<waveTemplate> templates;
    labelList driverOf(all.size(), -1);
    forAll(all, j)
    {
        if (!needCai || !all[j].tpl->valuesCai.empty())
        {
            driverOf[j] = templates.size();
            templates.push_back(all[j]);
        }
    }

    if (templates.empty())
    {
        FatalErrorInFunction
            << modelName << " is driven by Cai and no template has Cai."
            << exit(FatalError);
    }

    const label nTpl = templates.size();
    autoPtr<activeTensionModel> model
    (
        activeTensionModel::New(modelDict, nTpl)
    );

    scalar s = 0;
    templateDrive drive(templates, s);
    model->setElectromechanicalSignalProvider(drive);
    model->validateProvider();

    // Every template starts at its first sample, the resting state
    for (label i = 0; i < nTpl; ++i)
    {
        if (templates[i].tpl->times.size() != templates[0].tpl->times.size())
        {
            FatalErrorInFunction
                << "The templates have different lengths." << exit(FatalError);
        }
    }

    const scalarField& times = templates[0].tpl->times;
    const label nSamples = times.size();
    const scalar h = times[1] - times[0];
    const label nSub = max(label(1), label(ceil(h/TaDt - 1e-9)));
    const scalar dtSub = h/nSub;

    s = times[0];
    if (needCai)
    {
        scalarField restingCai(nTpl);
        for (label i = 0; i < nTpl; ++i)
        {
            restingCai[i] = drive.signal(i, CouplingSignal::CAI);
        }
        model->preconditionToRestingState(restingCai);
    }

    List<scalarField> tables(nTpl, scalarField(nSamples, 0.0));
    const scalarField lambda(nTpl, 1.0);
    scalarField Ta(nTpl, 0.0);

    for (label j = 1; j < nSamples; ++j)
    {
        for (label m = 0; m < nSub; ++m)
        {
            const scalar tStep = times[j - 1] + m*dtSub;
            s = tStep + dtSub;
            model->calculateTension(tStep, dtSub, lambda, Ta);
        }

        // Stretch 1 throughout; the model's kPa times TaScale
        for (label i = 0; i < nTpl; ++i)
        {
            tables[i][j] = TaScale*Ta[i];
        }
        if (j == 1)
        {
            for (label i = 0; i < nTpl; ++i)
            {
                tables[i][0] = tables[i][1];
            }
        }
    }

    List<scalarField> allTables(all.size());
    forAll(all, j)
    {
        if (driverOf[j] >= 0)
        {
            allTables[j] = tables[driverOf[j]];
        }
    }

    return allTables;
}


} // End unnamed namespace


int main(int argc, char *argv[])
{
    argList::addNote
    (
        "Write the voltage wave of a steady eikonal run from its "
        "activationTime and the personalizedTemplates of an ECG domain"
    );

    argList::noParallel();
    timeSelector::addOptions();

    argList::addOption("dt", "seconds", "Output interval");
    argList::addOption("tStart", "seconds", "First time (default 0)");
    argList::addOption("tEnd", "seconds", "Last time");
    argList::addOption
    (
        "ecgDomain",
        "name",
        "ECG domain whose personalizedTemplates are used"
    );
    argList::addOption
    (
        "ionicModel",
        "name",
        "Only this block of the templates' ionicModels"
    );
    argList::addOption
    (
        "fields",
        "wordList",
        "Fields to write, from Vm, Cai and Ta (default Vm, Cai when a "
        "template has it, and Ta with -activeTension)"
    );
    argList::addOption
    (
        "activeTension",
        "model",
        "Also write Ta: this activeTensionModel driven by the templates, "
        "isometric"
    );
    argList::addOption
    (
        "TaScale",
        "factor",
        "Model units (kPa) to Pa (default 1e3, the electromechanics default)"
    );
    argList::addOption
    (
        "TaDt",
        "seconds",
        "Largest step of the active tension model (default 1e-5)"
    );
    argList::addOption
    (
        "output",
        "dir",
        "Case folder, relative to the case (default wave)"
    );
    argList::addBoolOption("ascii", "Write ascii instead of binary");
    argList::addBoolOption
    (
        "overwrite",
        "Remove the time directories the output folder holds"
    );

    #include "setRootCase.H"
    #include "createTime.H"

    // The last selected time, the latest without a time option
    const instantList timeDirs(timeSelector::select0(runTime, args));
    runTime.setTime(timeDirs.last(), timeDirs.size() - 1);

    fvMesh mesh
    (
        IOobject
        (
            fvMesh::defaultRegion,
            runTime.timeName(),
            runTime,
            IOobject::MUST_READ
        )
    );

    const bool binary = !args.found("ascii");

    // Inputs

    if (!args.found("dt"))
    {
        FatalErrorInFunction
            << "-dt is required: the output interval in seconds."
            << exit(FatalError);
    }

    const scalar dt = args.get<scalar>("dt");

    if (dt <= 0)
    {
        FatalErrorInFunction
            << "-dt must be positive, not " << dt << exit(FatalError);
    }

    const scalar tStart = args.getOrDefault<scalar>("tStart", 0);

    Info<< "Reading activationTime from time " << runTime.timeName() << endl;

    volScalarField activationTime
    (
        IOobject
        (
            "activationTime",
            runTime.timeName(),
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        ),
        mesh
    );

    const electroDictionaries dictionaries(runTime, mesh.name());
    const dictionary& ecgDomains = dictionaries.ecg();

    word domainName;
    if (!args.readIfPresent("ecgDomain", domainName))
    {
        for (const entry& e : ecgDomains)
        {
            if (e.isDict() && e.dict().found("personalizedTemplates"))
            {
                domainName = e.keyword();
                break;
            }
        }

        if (domainName.empty())
        {
            FatalErrorInFunction
                << "No ECG domain of "
                << dictionaries.relativePath(electroDictionaries::ecgFile)
                << " has personalizedTemplates. Name one with -ecgDomain."
                << exit(FatalError);
        }
    }

    const dictionary& ecgDict = dictionaries.ecgEntry(domainName);
    const dictionary& templatesDict = ecgDict.subDict("personalizedTemplates");
    ionicTemplates::checkControls(templatesDict);

    const scalarField& tau = activationTime.primitiveField();
    scalar maxActivation = -GREAT;
    scalar minActivation = GREAT;
    label nNotActivated = 0;
    for (const scalar x : tau)
    {
        maxActivation = max(maxActivation, x);
        minActivation = min(minActivation, x);
        if (x < 0)
        {
            ++nNotActivated;
        }
    }

    scalar tEnd = maxActivation + templatesDict.get<scalar>("duration");
    if (!args.readIfPresent("tEnd", tEnd) && ecgDict.found("sampling"))
    {
        ecgDict.subDict("sampling").readIfPresent("end", tEnd);
    }

    if (tEnd < tStart)
    {
        FatalErrorInFunction
            << "tEnd " << tEnd << " is before tStart " << tStart
            << exit(FatalError);
    }

    const label nSteps = label(floor((tEnd - tStart)/dt + 1e-9)) + 1;

    Info<< "ECG domain " << domainName << ", " << mesh.nCells() << " cells"
        << nl
        << "activationTime from " << minActivation << " to " << maxActivation
        << " s, " << nNotActivated << " cells not activated" << nl
        << "Times " << tStart << " to " << tEnd << " s every " << dt << " s ("
        << nSteps << " times)" << endl;

    // Templates, and the blocks they belong to

    List<ionicTemplates::DynamicTemplate> allTemplates;
    List<scalarField> allWeights;
    ionicTemplates::generateWithWeights
    (
        mesh,
        templatesDict,
        dictionaries.heterogeneityDict(),
        allTemplates,
        allWeights
    );

    // Name and block of each template, in the order of generateWithWeights
    wordList blockNames;
    wordList tplNames;
    wordList tplBlocks;
    if (templatesDict.found("ionicModels"))
    {
        const dictionary& blocksDict = templatesDict.subDict("ionicModels");
        blockNames = compositeIonicModel::blockNames(blocksDict);

        for (const word& block : blockNames)
        {
            const dictionary* hetPtr =
                blocksDict.subDict(block).findDict("ionicHeterogeneity");

            const wordList regions
            (
                hetPtr ? regionNames(*hetPtr) : wordList(1, word::null)
            );

            for (const word& region : regions)
            {
                tplNames.push_back
                (
                    region.empty() ? block : word(block + '.' + region)
                );
                tplBlocks.push_back(block);
            }
        }
    }
    else
    {
        tplNames = regionNames(dictionaries.heterogeneity());
        tplBlocks.setSize(tplNames.size(), word::null);
    }

    if (tplNames.size() != allTemplates.size())
    {
        FatalErrorInFunction
            << allTemplates.size() << " templates for the " << tplNames.size()
            << " regions " << tplNames << exit(FatalError);
    }

    word chosenBlock;
    const bool oneBlock = args.readIfPresent("ionicModel", chosenBlock);

    if (oneBlock && blockNames.find(chosenBlock) < 0)
    {
        FatalErrorInFunction
            << "-ionicModel " << chosenBlock << " is not a block of the "
            << "templates' ionicModels. Blocks: " << blockNames
            << exit(FatalError);
    }

    List<waveTemplate> templates;
    wordList noCells;
    forAll(allTemplates, j)
    {
        if (oneBlock && tplBlocks[j] != chosenBlock)
        {
            continue;
        }

        if (max(allWeights[j]) <= 0)
        {
            noCells.push_back(tplNames[j]);
            continue;
        }

        templates.push_back
        (
            waveTemplate
            {
                tplNames[j], &allTemplates[j], &allWeights[j]
            }
        );
    }

    if (templates.empty())
    {
        FatalErrorInFunction
            << "No template has cells to write." << exit(FatalError);
    }

    Info<< "Templates:";
    for (const waveTemplate& wt : templates)
    {
        Info<< ' ' << wt.name;
    }
    Info<< endl;

    if (noCells.size())
    {
        Info<< "Templates without cells, not used:";
        for (const word& name : noCells)
        {
            Info<< ' ' << name;
        }
        Info<< endl;
    }

    checkTimeStep(templates, dt);

    // Output folder

    const fileName output(args.getOrDefault<fileName>("output", "wave"));

    if
    (
        output.empty()
     || output.isAbsolute()
     || output.find("..") != string::npos
    )
    {
        FatalErrorInFunction
            << "-output must be a folder inside the case, not " << output
            << exit(FatalError);
    }

    const fileName waveDir(runTime.path()/output);

    word taModel;
    const bool withTa = args.readIfPresent("activeTension", taModel);
    const scalar TaScale = args.getOrDefault<scalar>("TaScale", 1e3);
    const scalar TaDt = args.getOrDefault<scalar>("TaDt", 1e-5);

    wordList withoutCai;
    for (const waveTemplate& wt : templates)
    {
        if (wt.tpl->valuesCai.empty())
        {
            withoutCai.push_back(wt.name);
        }
    }

    wordList fieldNames({"Vm"});
    if (withoutCai.size() < templates.size())
    {
        fieldNames.push_back("Cai");
    }
    if (withTa)
    {
        fieldNames.push_back("Ta");
    }
    args.readIfPresent("fields", fieldNames);

    for (const word& name : fieldNames)
    {
        if (name == "Cai" && withoutCai.size() == templates.size())
        {
            FatalErrorInFunction
                << "The templates have no Cai. Write Vm only."
                << exit(FatalError);
        }
        if (name == "Cai" && withoutCai.size())
        {
            Info<< "Cai is NaN on the cells of the templates without Cai:";
            for (const word& wt : withoutCai)
            {
                Info<< ' ' << wt;
            }
            Info<< endl;
        }
        if (name != "Vm" && name != "Cai" && name != "Ta")
        {
            FatalErrorInFunction
                << "Field " << name << " is not available. Choose from Vm, "
                << "Cai and Ta." << exit(FatalError);
        }
        if (name == "Ta" && !withTa)
        {
            FatalErrorInFunction
                << "Ta needs -activeTension <model>." << exit(FatalError);
        }
    }

    // Values, and at least one 4 kB file-system block per file
    const scalar bytesPerValue = binary ? 8.0 : 12.0;
    const scalar nFiles = scalar(nSteps)*scalar(fieldNames.size());
    const scalar estimate =
        nFiles*(scalar(mesh.nCells())*bytesPerValue + 4096);
    const scalar available = freeBytes(runTime.path());

    Info<< nl << "Estimated size " << estimate/1e9 << " GB, "
        << available/1e9 << " GB free" << endl;

    if (estimate > 0.9*available)
    {
        FatalErrorInFunction
            << "The output needs about " << estimate/1e9 << " GB and "
            << available/1e9 << " GB are free. Raise -dt or narrow -tStart "
            << "and -tEnd." << exit(FatalError);
    }

    {
        const fileNameList existing(readDir(waveDir, fileName::DIRECTORY));
        for (const fileName& dir : existing)
        {
            scalar value;
            if (readScalar(dir, value))
            {
                if (!args.found("overwrite"))
                {
                    FatalErrorInFunction
                        << waveDir << " already holds time directories. "
                        << "Use -overwrite to remove them."
                        << exit(FatalError);
                }
                rmDir(waveDir/dir);
            }
        }
    }

    mkDir(waveDir);
    makeWaveCase(waveDir, output, tStart, tEnd, dt);

    Time waveTime
    (
        Time::controlDictName,
        args.rootPath(),
        args.caseName()/output,
        "system",
        "constant",
        false,
        false
    );

    const IOstreamOption streamOpt
    (
        binary ? IOstreamOption::BINARY : IOstreamOption::ASCII
    );

    // Cells that have a value
    boolList valued(mesh.nCells(), false);
    for (const waveTemplate& wt : templates)
    {
        forAll(valued, celli)
        {
            if ((*wt.weight)[celli] > 0)
            {
                valued[celli] = true;
            }
        }
    }

    // Table of each field on every template's time axis

    List<scalarField> taTables;
    if (fieldNames.found("Ta"))
    {
        Info<< nl << "Active tension: " << taModel << ", isometric, "
            << "TaScale " << TaScale << ", step " << TaDt << " s" << endl;

        taTables = activeTensionTables(templates, taModel, TaScale, TaDt);

        forAll(templates, j)
        {
            if (taTables[j].empty())
            {
                Info<< "  " << templates[j].name << ": no Cai, Ta is NaN"
                    << endl;
                continue;
            }

            const scalarField& times = templates[j].tpl->times;
            const label peak = findMax(taTables[j]);
            Info<< "  " << templates[j].name << ": Ta peak "
                << taTables[j][peak]/TaScale << " kPa ("
                << taTables[j][peak] << " Pa), "
                << times[peak]*1e3 << " ms after the upstroke" << endl;
        }
    }

    List<List<const scalarField*>> series(fieldNames.size());
    scalarList scales(fieldNames.size(), 1.0);
    forAll(fieldNames, fieldi)
    {
        series[fieldi].setSize(templates.size());
        forAll(templates, j)
        {
            const word& name = fieldNames[fieldi];
            series[fieldi][j] =
                name == "Vm"  ? &templates[j].tpl->valuesMv
              : name == "Cai" ? &templates[j].tpl->valuesCai
              :                 &taTables[j];
        }
        if (fieldNames[fieldi] == "Vm")
        {
            scales[fieldi] = 1e-3;                  // template mV to V
        }
    }

    // Time directories

    PtrList<volScalarField> fields(fieldNames.size());
    forAll(fieldNames, fieldi)
    {
        const word& name = fieldNames[fieldi];
        fields.set
        (
            fieldi,
            new volScalarField
            (
                IOobject
                (
                    name,
                    waveTime.timeName(),
                    waveTime,
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                mesh,
                dimensionedScalar
                (
                    name,
                    name == "Vm"
                  ? dimVoltage
                  : name == "Cai" ? dimMoles/dimVolume : dimPressure,
                    0
                ),
                "zeroGradient"
            )
        );
    }

    for (label step = 0; step < nSteps; ++step)
    {
        const scalar t = tStart + scalar(step)*dt;
        waveTime.setTime(t, step + 1);

        Info<< "t = " << waveTime.timeName();

        forAll(fields, fieldi)
        {
            volScalarField& field = fields[fieldi];
            scalarField& values = field.primitiveFieldRef();
            const scalar scale = scales[fieldi];

            scalar lo = GREAT, hi = -GREAT;
            forAll(values, celli)
            {
                if (valued[celli])
                {
                    values[celli] =
                        scale
                       *waveValue
                        (
                            templates, series[fieldi], celli, tau[celli], t
                        );
                    // A comparison with NaN raises the trapped FE_INVALID
                    if (!std::isnan(values[celli]))
                    {
                        lo = min(lo, values[celli]);
                        hi = max(hi, values[celli]);
                    }
                }
                else
                {
                    values[celli] = noValue;
                }
            }
            field.correctBoundaryConditions();

            field.instance() = waveTime.timeName();
            field.writeObject(streamOpt, true);

            Info<< "  " << field.name() << " [" << lo << ", " << hi << "]";
        }
        Info<< endl;
    }

    Info<< nl << "Wrote " << nSteps << " times to " << waveDir << nl
        << "Open " << waveDir/(output.name() + ".foam") << " in ParaView"
        << nl << "End" << nl << endl;

    return 0;
}


// ************************************************************************* //
