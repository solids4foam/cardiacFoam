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
#include "eikonalIonicMyocardiumDomain.H"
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

        // Static input: read from the latest time directory that holds it,
        // so a restart from a later time falls back to 0.
        const volScalarField transmuralField
        (
            IOobject
            (
                fieldName,
                mesh.time().findInstance(mesh.dbDir(), fieldName),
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
    // Static input: read from the latest time directory that holds it,
    // so a restart from a later time falls back to 0.
    const volScalarField namedField
    (
        IOobject
        (
            fieldName,
            mesh.time().findInstance(mesh.dbDir(), fieldName),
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
    const labelList blockOfCell
    (
        toMyocardium
        (
            mesh,
            cellModel,
            labelField
            (
                compositeIonicModel::cellBlocks(mesh, blocksDict, blockNames)
            )
        )
    );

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
    const scalar initialDeltaT,
    const Switch solveVmWithinODESolver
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

    const wordList blockNames(compositeIonicModel::blockNames(blocksDict));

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
        const dictionary& region = blocksDict.subDict(blockNames[k]);
        // Replace the whole solver to avoid inheriting options for another method.
        if (region.found("ODESolver")) memberDictPtr->remove("ODESolver");
        memberDictPtr->merge(region);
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
            initialDeltaT,
            solveVmWithinODESolver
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


//- The ionic model of the myocardium: one per ionicModels block, or the
//  ionicModel of cellModel, with its ionicHeterogeneity
autoPtr<ionicModel> newIonicModel
(
    const fvMesh& mesh,
    const dictionary& cellModel,
    const label nCells,
    const scalar initialDeltaT,
    const Switch solveVmWithinODESolver
)
{
    if (cellModel.found("ionicModels"))
    {
        return newCompositeIonicModel
        (
            mesh, cellModel, nCells, initialDeltaT, solveVmWithinODESolver
        );
    }

    autoPtr<ionicModel> ionicModelPtr =
        ionicModel::New
        (
            cellModel, nCells, initialDeltaT, solveVmWithinODESolver
        );

    configureHeterogeneity
    (
        mesh, cellModel, cellModel, ionicModelPtr(), nullptr
    );

    return ionicModelPtr;
}


//- Register single-cell pre-pacing of the tissue model on the myocardium
//  mesh when prePacingProperties enables it. Vm, when given, is seeded too.
void registerPrePacing
(
    const fvMesh& mesh,
    const fvMesh& myocardiumMesh,
    const dictionary& cellModel,
    const scalar initialDeltaT,
    ionicModel& tissueModel,
    volScalarField* VmPtr
)
{
    if (!prePacingIO::configFor(mesh, word::null).enabled)
    {
        return;
    }

    // The heterogeneity field of each ionic population, at its points
    List<scalarField> heterogeneityFieldValues;
    tissueModel.visitPopulations
    (
        [&](ionicModel& member, const labelList* points)
        {
            const dictionary& memberDict = member.dict();
            heterogeneityFieldValues.append
            (
                memberDict.found("ionicHeterogeneity")
              ? pointValues
                (
                    readTransmuralDistance
                    (
                        mesh,
                        cellModel,
                        memberDict.subDict("ionicHeterogeneity")
                    ),
                    points
                )
              : scalarField()
            );
        }
    );

    // Owned by the myocardium mesh registry, where coupled models look it up.
    myocardiumPrePacing* prePacingPtr =
        new myocardiumPrePacing
        (
            myocardiumMesh,
            initialDeltaT,
            tissueModel,
            heterogeneityFieldValues,
            VmPtr
        );
    prePacingPtr->store();
}

} // End anonymous namespace


autoPtr<myocardiumDomainInterface> myocardiumDomainInterface::New
(
    const fvMesh& mesh,
    const word& model,
    const dictionary& myocardium,
    const dictionary* cellModelPtr,
    const dictionary& conductionSystem,
    scalar initialDeltaT,
    const bool externalPhiE
)
{
    if (model == eikonalMyocardiumDomain::modelName)
    {
        return autoPtr<myocardiumDomainInterface>
        (
            new eikonalMyocardiumDomain(mesh, myocardium, conductionSystem)
        );
    }

    // ionicProperties with the entries of myocardiumProperties
    const dictionary& cellModel = *cellModelPtr;

    if (model == eikonalIonicMyocardiumDomain::modelName)
    {
        // Each myocardium cell integrates its own voltage
        autoPtr<eikonalIonicMyocardiumDomain> eikonalPtr
        (
            new eikonalIonicMyocardiumDomain
            (
                mesh,
                myocardium,
                conductionSystem,
                newIonicModel
                (
                    mesh,
                    cellModel,
                    myocardiumDomain::configuredCellCount(mesh, myocardium),
                    initialDeltaT,
                    true
                )
            )
        );

        // Restored cells never enter the single-cell pacing loop.
        if (!eikonalPtr->readRestartState())
        {
            registerPrePacing
            (
                mesh,
                eikonalPtr->mesh(),
                cellModel,
                initialDeltaT,
                *eikonalPtr->ionicModelPtr(),
                nullptr
            );
        }

        return autoPtr<myocardiumDomainInterface>(eikonalPtr.ptr());
    }

    const bool composite = cellModel.found("ionicModels");
    const label nCells =
        myocardiumDomain::configuredCellCount(mesh, myocardium);

    autoPtr<ionicModel> ionicModelPtr =
        newIonicModel(mesh, cellModel, nCells, initialDeltaT, false);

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
            model + "Solver",
            myocardium,
            std::move(ionicModelPtr),
            std::move(verificationModelPtr),
            externalPhiE
        )
    );

    // Restored tissue never enters the single-cell pacing loop.
    if (!tissuePtr->readRestartState())
    {
        volScalarField& Vm = tissuePtr->VmRef();

        registerPrePacing
        (
            mesh,
            Vm.mesh(),
            cellModel,
            initialDeltaT,
            *tissuePtr->ionicModelPtr(),
            &Vm
        );
    }

    return autoPtr<myocardiumDomainInterface>(tissuePtr.ptr());
}

} // End namespace Foam

// ************************************************************************* //
