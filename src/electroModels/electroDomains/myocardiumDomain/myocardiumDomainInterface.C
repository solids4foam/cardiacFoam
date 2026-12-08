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

#include "myocardiumDomainInterface.H"
#include "myocardiumDomain.H"
#include "eikonalMyocardiumDomain.H"
#include "ionicModel.H"
#include "compositeIonicModel.H"
#include "ionicHeterogeneity.H"
#include "electroVerificationModel.H"
#include "error.H"
#include "fvMeshSubset.H"
#include "emptyPolyPatch.H"
#include "volFields.H"
#include "prePacingIO.H"
#include "myocardiumPrePacing.H"

namespace Foam
{

namespace
{

//- Values of a full-mesh field on the myocardium cells
template<class Type>
Field<Type> toMyocardium
(
    const fvMesh& mesh,
    const dictionary& cellModel,
    const Field<Type>& fullValues
)
{
    if (!cellModel.found("cellZone"))
    {
        return fullValues;
    }

    const word cellZoneName(cellModel.lookup("cellZone"));
    const label zoneId = mesh.cellZones().findZoneID(cellZoneName);

    if (zoneId < 0)
    {
        FatalErrorInFunction
            << "Cannot find myocardium cellZone '" << cellZoneName
            << "' on mesh '" << mesh.name() << "'."
            << exit(FatalError);
    }

    fvMeshSubset subset(mesh);
    subset.setCellSubset(mesh.cellZones()[zoneId]);

    return Field<Type>(fullValues, subset.cellMap());
}


scalarField readTransmuralDistance
(
    const fvMesh& mesh,
    const dictionary& cellModel,
    const dictionary& heterogeneityDict
)
{
    scalarField fullValues;

    const word mode(heterogeneityDict.lookup("mode"));

    if (mode == "cellZoneRegions")
    {
        fullValues.setSize(mesh.nCells(), -1.0);
        const dictionary& regionsDict = heterogeneityDict.subDict("regions");

        // Parse cellZone regions with the shared validator.
        const List<ionicHeterogeneity::NamedCellZoneRegion> regions =
            ionicHeterogeneity::parseNamedCellZoneRegions(regionsDict);

        forAll(regions, regionIndex)
        {
            const word& zoneName = regions[regionIndex].cellZone;
            const label zoneId = mesh.cellZones().findZoneID(zoneName);

            if (zoneId < 0)
            {
                FatalErrorInFunction
                    << "ionicHeterogeneity region '"
                    << regions[regionIndex].name << "' specifies cellZone '"
                    << zoneName << "' but it does not exist on mesh '"
                    << mesh.name() << "'."
                    << exit(FatalError);
            }

            const labelList& zoneCells = mesh.cellZones()[zoneId];
            forAll(zoneCells, i)
            {
                if (fullValues[zoneCells[i]] >= 0.0)
                {
                    FatalErrorInFunction
                        << "ionicHeterogeneity cellZoneRegions: cell "
                        << zoneCells[i] << " belongs to more than one "
                        << "region's cellZone ('"
                        << regions[regionIndex].name << "' and an earlier "
                        << "region both claim it)."
                        << exit(FatalError);
                }

                fullValues[zoneCells[i]] = scalar(regionIndex);
            }
        }
    }
    else
    {
        if (!heterogeneityDict.found("field"))
        {
            FatalErrorInFunction
                << "ionicHeterogeneity mode '" << mode << "' requires a "
                << "'field' entry naming the scalar field to read region "
                << "membership from."
                << exit(FatalError);
        }

        const word fieldName(heterogeneityDict.lookup("field"));

        const volScalarField transmuralField
        (
            IOobject
            (
                fieldName,
                mesh.time().timeName(),
                mesh,
                IOobject::MUST_READ,
                IOobject::NO_WRITE
            ),
            mesh
        );
        fullValues = transmuralField.primitiveField();
    }

    return toMyocardium(mesh, cellModel, fullValues);
}


scalarField readNamedScalarField
(
    const fvMesh& mesh,
    const dictionary& cellModel,
    const word& fieldName
)
{
    const volScalarField namedField
    (
        IOobject
        (
            fieldName,
            mesh.time().timeName(),
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        ),
        mesh
    );

    return toMyocardium(mesh, cellModel, namedField.primitiveField());
}


//- Myocardium values at the given points, or all values without points
scalarField pointValues(const scalarField& values, const labelList* points)
{
    return points ? scalarField(values, *points) : values;
}


//- Configure the ionicHeterogeneity of modelDict on model at points
void configureHeterogeneity
(
    const fvMesh& mesh,
    const dictionary& cellModel,
    const dictionary& modelDict,
    ionicModel& model,
    const labelList* points
)
{
    if (!modelDict.found("ionicHeterogeneity"))
    {
        return;
    }

    const dictionary& heterogeneityDict =
        modelDict.subDict("ionicHeterogeneity");

    if (heterogeneityDict.found("field") && !heterogeneityDict.found("mode"))
    {
        FatalErrorInFunction
            << "ionicHeterogeneity has a 'field' entry but no 'mode' entry. "
            << "'mode' is required whenever region heterogeneity is "
            << "configured: namedRegions or cellZoneRegions."
            << exit(FatalError);
    }

    if (heterogeneityDict.found("mode"))
    {
        model.configureIonicHeterogeneity
        (
            pointValues
            (
                readTransmuralDistance(mesh, cellModel, heterogeneityDict),
                points
            ),
            heterogeneityDict
        );
    }

    if (heterogeneityDict.found("gradientAxes"))
    {
        const dictionary& axesDict = heterogeneityDict.subDict("gradientAxes");

        forAllConstIter(dictionary, axesDict, iter)
        {
            const dictionary& axisDict = axesDict.subDict(iter().keyword());
            const word fieldName(axisDict.lookup("field"));

            model.configureGradientAxisHeterogeneity
            (
                pointValues
                (
                    readNamedScalarField(mesh, cellModel, fieldName),
                    points
                ),
                axisDict
            );
        }
    }
}


//- Block of every myocardium cell, from each block's cellZone or field range
labelList readBlockOfCell
(
    const fvMesh& mesh,
    const dictionary& cellModel,
    const dictionary& blocksDict,
    const wordList& blockNames
)
{
    labelField fullBlock(mesh.nCells(), -1);

    auto claim = [&](const label celli, const label k)
    {
        if (fullBlock[celli] >= 0)
        {
            FatalErrorInFunction
                << "ionicModels: cell " << celli << " belongs to blocks '"
                << blockNames[fullBlock[celli]] << "' and '" << blockNames[k]
                << "'." << exit(FatalError);
        }
        fullBlock[celli] = k;
    };

    forAll(blockNames, k)
    {
        const dictionary& blockDict = blocksDict.subDict(blockNames[k]);
        const bool byZone = blockDict.found("cellZone");
        const bool byField = blockDict.found("field");

        if (byZone == byField)
        {
            FatalIOErrorInFunction(blockDict)
                << "ionicModels block '" << blockNames[k] << "' needs either "
                << "'cellZone' or 'field' with 'range'."
                << exit(FatalIOError);
        }

        if (byZone)
        {
            const word zoneName(blockDict.get<word>("cellZone"));
            const label zoneId = mesh.cellZones().findZoneID(zoneName);

            if (zoneId < 0)
            {
                FatalErrorInFunction
                    << "ionicModels block '" << blockNames[k]
                    << "' specifies cellZone '" << zoneName
                    << "' but it does not exist on mesh '" << mesh.name()
                    << "'." << exit(FatalError);
            }

            for (const label celli : mesh.cellZones()[zoneId])
            {
                claim(celli, k);
            }
        }
        else
        {
            const scalarList range(blockDict.lookup("range"));

            if (range.size() != 2 || range[0] > range[1])
            {
                FatalIOErrorInFunction(blockDict)
                    << "ionicModels block '" << blockNames[k] << "': range "
                    << "must be two values (min max) with min <= max, got "
                    << range << exit(FatalIOError);
            }

            const volScalarField field
            (
                IOobject
                (
                    blockDict.get<word>("field"),
                    mesh.time().timeName(),
                    mesh,
                    IOobject::MUST_READ,
                    IOobject::NO_WRITE
                ),
                mesh
            );

            forAll(field, celli)
            {
                if (field[celli] >= range[0] && field[celli] <= range[1])
                {
                    claim(celli, k);
                }
            }
        }
    }

    const labelList blockOfCell(toMyocardium(mesh, cellModel, fullBlock));

    label nUnassigned = 0;
    for (const label k : blockOfCell)
    {
        if (k < 0)
        {
            ++nUnassigned;
        }
    }
    reduce(nUnassigned, sumOp<label>());

    if (nUnassigned)
    {
        FatalErrorInFunction
            << "ionicModels: " << nUnassigned << " myocardium cells belong "
            << "to no block." << exit(FatalError);
    }

    return blockOfCell;
}


//- An ionic model per ionicModels block, each on the cells of its block
autoPtr<ionicModel> newCompositeIonicModel
(
    const fvMesh& mesh,
    const dictionary& cellModel,
    const label nCells,
    const scalar initialDeltaT
)
{
    for
    (
        const word key
      : {
            "ionicModel", "tissue", "sex", "dimension", "ionicHeterogeneity",
            "ionicConstantOverrides"
        }
    )
    {
        if (cellModel.found(key))
        {
            FatalIOErrorInFunction(cellModel)
                << "'" << key << "' belongs inside an ionicModels block when "
                << "ionicModels is set." << exit(FatalIOError);
        }
    }

    const dictionary& blocksDict = cellModel.subDict("ionicModels");

    DynamicList<word> names;
    for (const entry& e : blocksDict)
    {
        if (e.isDict())
        {
            names.append(e.keyword());
        }
    }
    const wordList blockNames(std::move(names));

    if (blockNames.empty())
    {
        FatalIOErrorInFunction(blocksDict)
            << "ionicModels has no blocks." << exit(FatalIOError);
    }

    const labelList blockOfCell
    (
        readBlockOfCell(mesh, cellModel, blocksDict, blockNames)
    );

    if (blockOfCell.size() != nCells)
    {
        FatalErrorInFunction
            << "ionicModels assigns " << blockOfCell.size() << " cells, the "
            << "myocardium has " << nCells << "." << exit(FatalError);
    }

    // Each member reads the shared settings, then its own block
    PtrList<dictionary> memberDicts(blockNames.size());
    UPtrList<const dictionary> memberDictRefs(blockNames.size());

    forAll(blockNames, k)
    {
        dictionary* memberDictPtr = new dictionary(cellModel);
        memberDictPtr->remove("ionicModels");
        memberDictPtr->merge(blocksDict.subDict(blockNames[k]));
        memberDictPtr->remove("cellZone");
        memberDictPtr->remove("field");
        memberDictPtr->remove("range");

        memberDicts.set(k, memberDictPtr);
        memberDictRefs.set(k, memberDictPtr);
    }

    compositeIonicModel* compositePtr =
        new compositeIonicModel
        (
            cellModel,
            blockNames,
            memberDictRefs,
            blockOfCell,
            initialDeltaT
        );

    forAll(blockNames, k)
    {
        configureHeterogeneity
        (
            mesh,
            cellModel,
            memberDicts[k],
            compositePtr->member(k),
            &compositePtr->points(k)
        );
    }

    return autoPtr<ionicModel>(compositePtr);
}

} // End anonymous namespace


autoPtr<myocardiumDomainInterface> myocardiumDomainInterface::New
(
    const fvMesh& mesh,
    const word& solverType,
    const dictionary& myocardium,
    const dictionary* cellModelPtr,
    const dictionary& conductionSystem,
    scalar initialDeltaT,
    const bool externalPhiE
)
{
    if (solverType == eikonalMyocardiumDomain::solverName)
    {
        return autoPtr<myocardiumDomainInterface>
        (
            new eikonalMyocardiumDomain(mesh, myocardium, conductionSystem)
        );
    }

    if (!cellModelPtr)
    {
        FatalErrorInFunction
            << "myocardiumSolver " << solverType << " integrates a cell "
            << "model, but no ionicProperties was given."
            << exit(FatalError);
    }

    // ionicProperties with the entries of myocardiumProperties
    const dictionary& cellModel = *cellModelPtr;

    const bool composite = cellModel.found("ionicModels");
    const label nCells =
        myocardiumDomain::configuredCellCount(mesh, myocardium);

    autoPtr<ionicModel> ionicModelPtr;

    if (composite)
    {
        if (prePacingIO::configFor(mesh, word::null).enabled)
        {
            FatalErrorInFunction
                << "prePacing is not available with ionicModels. Remove "
                << "constant/prePacingProperties." << exit(FatalError);
        }

        ionicModelPtr =
            newCompositeIonicModel
            (
                mesh, cellModel, nCells, initialDeltaT
            );
    }
    else
    {
        ionicModelPtr = ionicModel::New(cellModel, nCells, initialDeltaT);

        configureHeterogeneity
        (
            mesh, cellModel, cellModel, ionicModelPtr(), nullptr
        );
    }

    autoPtr<electroVerificationModel> verificationModelPtr =
        electroVerificationModel::New(cellModel);

    if (composite && verificationModelPtr)
    {
        FatalErrorInFunction
            << "A verification model is not available with ionicModels."
            << exit(FatalError);
    }

    autoPtr<myocardiumDomain> tissuePtr
    (
        myocardiumDomain::New
        (
            mesh,
            solverType,
            myocardium,
            std::move(ionicModelPtr),
            std::move(verificationModelPtr),
            externalPhiE
        )
    );

    // Vm exists only once myocardiumDomain::New has run -- prePacing must
    // follow it.
    if (prePacingIO::configFor(mesh, word::null).enabled)
    {
        volScalarField& Vm = tissuePtr->VmRef();

        scalarField heterogeneityFieldValues;
        if (cellModel.found("ionicHeterogeneity"))
        {
            heterogeneityFieldValues =
                readTransmuralDistance
                (
                    mesh,
                    cellModel,
                    cellModel.subDict("ionicHeterogeneity")
                );
        }

        // Owned by Vm's mesh registry, where coupled models look it up.
        myocardiumPrePacing* prePacingPtr =
            new myocardiumPrePacing
            (
                Vm.mesh(),
                cellModel,
                initialDeltaT,
                cellModel.found("ionicHeterogeneity")
              ? &heterogeneityFieldValues
              : nullptr,
                Vm.size()
            );
        prePacingPtr->store();

        prePacingPtr->paceIonic();
        prePacingPtr->seedIonic(*tissuePtr->ionicModelPtr(), Vm);
    }

    return autoPtr<myocardiumDomainInterface>(tissuePtr.ptr());
}

} // End namespace Foam

// ************************************************************************* //
