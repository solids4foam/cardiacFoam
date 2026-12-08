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
    recomputePseudoECG

Description
    Recompute the pseudo-ECG from stored Vm and conductivity fields without
    re-running the full simulation. Reads electrode positions from
    constant/ecgProperties, then iterates over every stored time
    directory, applies the Gima-Rudy dipole integral:

        phi(P) = sum_c  [ (sigma_c . grad(Vm)_c) . (x_c - P) * V_c
                          / |x_c - P|^3 ]

    and writes postProcessing/pseudoECG.dat (or a user-specified file).

    Use this utility after changing electrode positions in ecgProperties
    so you do not need to re-run the 3-D simulation.

Usage
    recomputeECG

    Options:
      -output   <path>   Override output file path
                         (default: postProcessing/pseudoECG.dat)
      -vmField  <name>   Name of the voltage field to read (default: Vm)
      -sigmaField <name> Override the canonical conductivity field name
      -tStart   <scalar> Skip time directories earlier than this value
      -tEnd     <scalar> Skip time directories later than this value

Author
    Simao Nieto de Castro, UCD.
\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "electroDictionaries.H"
#include "OFstream.H"
#include "fvc.H"
#include "PstreamReduceOps.H"
#include "infiniteMediumLeadField.H"
#include "conductivityFieldIO.H"
#include "sealedWallPolicy.H"

using namespace Foam;

List<word> readElectrodeNames
(
    const dictionary& electrodeDict
)
{
    List<word> names;
    forAllConstIter(dictionary, electrodeDict, iter)
    {
        names.append(iter().keyword());
    }
    return names;
}


List<vector> readElectrodePositions
(
    const dictionary& electrodeDict,
    const List<word>& names
)
{
    List<vector> positions(names.size());
    forAll(names, i)
    {
        positions[i] = electrodeDict.get<vector>(names[i]);
    }
    return positions;
}


// The first ECG entry with its own electrodePositions, else with shared ones
const dictionary& findECGDict(const dictionary& ecgProperties)
{
    const dictionary* fallbackDomainPtr = nullptr;

    forAllConstIter(dictionary, ecgProperties, iter)
    {
        if (iter().isDict() && iter().keyword() != "electrodePositions")
        {
            const dictionary& ecgDict = iter().dict();
            if (!fallbackDomainPtr)
            {
                fallbackDomainPtr = &ecgDict;
            }

            if (ecgDict.found("electrodePositions"))
            {
                return ecgDict;
            }
        }
    }

    if (fallbackDomainPtr && ecgProperties.found("electrodePositions"))
    {
        return *fallbackDomainPtr;
    }

    FatalErrorInFunction
        << "No ECG domain with 'electrodePositions' found in ecgProperties."
        << exit(FatalError);

    return ecgProperties;
}


int main(int argc, char *argv[])
{
    argList::addNote
    (
        "Recompute pseudo-ECG from stored Vm and conductivity fields.\n"
        "Electrode positions are read from constant/ecgProperties.\n"
        "Output: postProcessing/pseudoECG.dat"
    );

    timeSelector::addOptions();

    argList::addOption
    (
        "output",
        "fileName",
        "Output file path (default: postProcessing/pseudoECG.dat)"
    );
    argList::addOption
    (
        "vmField",
        "word",
        "Vm field name to read from each time directory (default: Vm)"
    );
    argList::addOption
    (
        "sigmaField",
        "word",
        "override the canonical conductivity field name"
    );

    #include "setRootCase.H"
    #include "createTime.H"

    instantList timeDirs = timeSelector::select0(runTime, args);

    if (timeDirs.empty())
    {
        FatalErrorInFunction
            << "No time directories selected. Run from the case root "
            << "or use -time to specify a range."
            << exit(FatalError);
    }

    #include "createMesh.H"

    const word vmFieldName = args.getOrDefault<word>("vmField", "Vm");

    // electroProperties and the files it declares
    const electroDictionaries dictionaries(runTime);
    const word myocardiumSolverType(dictionaries.myocardiumSolver());
    const dictionary& myocardium = dictionaries.myocardium();

    const word canonicalSigmaFieldName
    (
        myocardiumSolverType == "bidomainSolver"
      ? word("ConductivityIntracellular")
      : word("Conductivity")
    );

    const word sigmaFieldName =
        args.getOrDefault<word>
        (
            "sigmaField",
            canonicalSigmaFieldName
        );

    const dictionary& ecgProperties = dictionaries.ecg();
    const dictionary& ecgDict = findECGDict(ecgProperties);
    const dictionary* electrodeDictPtr = ecgDict.findDict("electrodePositions");

    if (!electrodeDictPtr)
    {
        electrodeDictPtr = ecgProperties.findDict("electrodePositions");
    }

    if (!electrodeDictPtr)
    {
        FatalErrorInFunction
            << "No electrodePositions dictionary found for the selected "
            << "pseudo-ECG domain."
            << exit(FatalError);
    }

    const dictionary& electrodeDict = *electrodeDictPtr;
    const List<word>   electrodeNames     = readElectrodeNames(electrodeDict);
    const List<vector> electrodePositions =
        readElectrodePositions(electrodeDict, electrodeNames);
    const label nElectrodes = electrodeNames.size();

    const scalar normFactor = infiniteMediumLeadField(ecgDict).scale();

    Info<< "Electrode positions:" << nl;
    forAll(electrodeNames, i)
    {
        Info<< "  " << electrodeNames[i] << " = " << electrodePositions[i] << nl;
    }
    Info<< endl;

    runTime.setTime(timeDirs[0], 0);
    mesh.readUpdate();

    const bool bidomain = myocardiumSolverType == "bidomainSolver";
    tmp<volTensorField> conductivityTmp = readConductivityField
    (
        mesh,
        mesh,
        nullptr,
        myocardium,
        conductivityFieldSpec
        {
            sigmaFieldName,
            bidomain
          ? word("conductivityIntracellular")
          : word("conductivity"),
            bidomain
          ? word("conductivityIntracellular")
          : word("conductivity")
        }
    );
    const volTensorField& conductivity = conductivityTmp();

    const tensorField& sigma = conductivity.primitiveField();
    const scalarField& cellVolumes  = mesh.V();
    const vectorField& cellCentres  = mesh.C().primitiveField();

    Info<< "Read conductivity tensor field '" << sigmaFieldName
        << "' with " << sigma.size() << " cells." << nl << endl;

    const fileName outputPath
    (
        args.getOrDefault<fileName>
        (
            "output",
            runTime.globalPath()/"postProcessing"/"pseudoECG.dat"
        )
    );

    if (Pstream::master())
    {
        mkDir(outputPath.path());
    }

    autoPtr<OFstream> osPtr;
    if (Pstream::master())
    {
        osPtr.reset(new OFstream(outputPath));
        OFstream& os = osPtr();
        os << "# time";
        forAll(electrodeNames, i)
        {
            os << "  " << electrodeNames[i];
        }
        os << nl;
    }

    Info<< "Processing " << timeDirs.size() << " time steps..." << nl << endl;

    forAll(timeDirs, timeI)
    {
        runTime.setTime(timeDirs[timeI], timeI);
        mesh.readUpdate();

        const scalar t = runTime.value();

        IOobject vmCheck
        (
            vmFieldName,
            runTime.timeName(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::NO_WRITE
        );
        if (!vmCheck.typeHeaderOk<volScalarField>(true))
        {
            Info<< "  Skipping t=" << t
                << " (no " << vmFieldName << " field)" << nl;
            continue;
        }

        volScalarField Vm
        (
            IOobject
            (
                vmFieldName,
                runTime.timeName(),
                mesh,
                IOobject::MUST_READ,
                IOobject::NO_WRITE
            ),
            mesh
        );
        sealedWallPolicy::publish
        (
            Vm,
            myocardium.get<Switch>("sealedHeartBoundary")
        );

        const tmp<volVectorField> tgradVm = fvc::grad(Vm);
        const vectorField& gradVm = tgradVm().primitiveField();

        scalarField values(nElectrodes, 0.0);

        forAll(cellCentres, cellI)
        {
            const vector dipole =
                (sigma[cellI] & gradVm[cellI]) * cellVolumes[cellI];

            for (label eI = 0; eI < nElectrodes; ++eI)
            {
                const vector rVec = cellCentres[cellI] - electrodePositions[eI];
                const scalar r    = mag(rVec);

                if (r > VSMALL)
                {
                    values[eI] += (dipole & rVec) / (r * r * r);
                }
            }
        }

        for (label eI = 0; eI < nElectrodes; ++eI)
        {
            reduce(values[eI], sumOp<scalar>());
        }

        forAll(values, eI)
        {
            values[eI] *= normFactor;
        }

        if (Pstream::master())
        {
            OFstream& os = osPtr();
            os << t;
            forAll(values, eI)
            {
                os << "  " << values[eI];
            }
            os << nl;
        }

        if (timeI % 50 == 0 || timeI == timeDirs.size() - 1)
        {
            Info<< "  t = " << t
                << "  (" << timeI + 1 << "/" << timeDirs.size() << ")" << nl;
        }
    }

    Info<< nl << "Written: " << outputPath << nl;
    Info<< nl << "End" << nl << endl;

    return 0;
}


// ************************************************************************* //
