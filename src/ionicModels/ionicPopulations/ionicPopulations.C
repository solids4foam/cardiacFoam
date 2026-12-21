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

#include "ionicPopulations.H"
#include "compositeIonicModel.H"
#include "ionicHeterogeneity.H"
#include "fvMeshSubset.H"
#include "volFields.H"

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
        const labelList regionOfCell
        (
            ionicHeterogeneity::cellZoneRegionOfCell
            (
                mesh, heterogeneityDict.subDict("regions")
            )
        );

        fullValues.setSize(regionOfCell.size());
        forAll(regionOfCell, celli)
        {
            fullValues[celli] = scalar(regionOfCell[celli]);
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


} // End anonymous namespace


void ionicPopulations::oneTissue(population& pop, const label nPoints)
{
    pop.regions.setSize(1);
    pop.regions[0].name =
        pop.model.dict().lookupOrDefault<word>("tissue", "myocyte");
    pop.regionOfPoint.setSize(nPoints, 0);
}


void ionicPopulations::regionTissues
(
    population& pop,
    const dictionary& heterogeneityDict,
    const scalarField& fieldValues
)
{
    const word mode(heterogeneityDict.lookup("mode"));
    pop.regionOfPoint.setSize(fieldValues.size(), 0);

    if (mode == "cellZoneRegions")
    {
        const List<ionicHeterogeneity::NamedCellZoneRegion> regions =
            ionicHeterogeneity::parseNamedCellZoneRegions
            (
                heterogeneityDict.subDict("regions")
            );

        pop.regions.setSize(regions.size());
        forAll(regions, regionI)
        {
            pop.regions[regionI].name = regions[regionI].name;
            pop.regions[regionI].fieldValue = regionI;
        }

        forAll(pop.regionOfPoint, i)
        {
            pop.regionOfPoint[i] = label(round(fieldValues[i]));
        }
        return;
    }

    // namedRegions: the dominant region of every point
    const List<ionicHeterogeneity::NamedFieldRegion> regions =
        ionicHeterogeneity::parseNamedFieldRegions
        (
            heterogeneityDict.subDict("regions")
        );

    wordList regionNames(regions.size());
    pop.regions.setSize(regions.size());
    forAll(regions, regionI)
    {
        regionNames[regionI] = regions[regionI].name;
        pop.regions[regionI].name = regions[regionI].name;
        pop.regions[regionI].fieldValue =
            0.5*(regions[regionI].rangeMin + regions[regionI].rangeMax);
    }

    const word transitionMode
    (
        heterogeneityDict.lookupOrDefault<word>("transitionMode", "hard")
    );
    const scalar transitionWidth =
        heterogeneityDict.lookupOrDefault<scalar>("transitionWidth", 0.0);
    const word smoothing
    (
        heterogeneityDict.lookupOrDefault<word>("smoothing", "smoothstep")
    );

    forAll(pop.regionOfPoint, i)
    {
        const scalar t = min(max(fieldValues[i], scalar(0.0)), scalar(1.0));
        const List<ionicHeterogeneity::NamedRegionWeight> weights =
            ionicHeterogeneity::namedRegionWeightsAt
            (
                t, regions, transitionWidth, smoothing, transitionMode
            );

        label dominant = 0;
        forAll(weights, wI)
        {
            if (weights[wI].weight > weights[dominant].weight)
            {
                dominant = wI;
            }
        }

        pop.regionOfPoint[i] = regionNames.find(weights[dominant].name);
        if (weights.size() > 1)
        {
            ++pop.nBlended;
        }
    }
}


void ionicPopulations::configure
(
    const fvMesh& mesh,
    const dictionary& cellModel,
    const dictionary& modelDict,
    population& pop,
    const label nPoints
)
{
    if (!modelDict.found("ionicHeterogeneity"))
    {
        oneTissue(pop, nPoints);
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
        const scalarField fieldValues
        (
            pointValues
            (
                readTransmuralDistance(mesh, cellModel, heterogeneityDict),
                pop.points
            )
        );
        pop.model.configureIonicHeterogeneity(fieldValues, heterogeneityDict);
        regionTissues(pop, heterogeneityDict, fieldValues);
    }
    else
    {
        oneTissue(pop, nPoints);
    }

    if (heterogeneityDict.found("gradientAxes"))
    {
        const dictionary& axesDict = heterogeneityDict.subDict("gradientAxes");

        forAllConstIter(dictionary, axesDict, iter)
        {
            const dictionary& axisDict = axesDict.subDict(iter().keyword());
            const word fieldName(axisDict.lookup("field"));

            pop.model.configureGradientAxisHeterogeneity
            (
                pointValues
                (
                    readNamedScalarField(mesh, cellModel, fieldName),
                    pop.points
                ),
                axisDict
            );
        }
    }
}


ionicPopulations::ionicPopulations
(
    const dictionary& dict,
    const label nPoints,
    const scalar initialDeltaT,
    const Switch solveVmWithinODESolver
)
:
    model_
    (
        ionicModel::New(dict, nPoints, initialDeltaT, solveVmWithinODESolver)
    ),
    populations_(1)
{
    populations_.set(0, new population(model_(), nullptr));
    oneTissue(populations_[0], nPoints);
}


ionicPopulations::ionicPopulations
(
    const fvMesh& mesh,
    const dictionary& cellModel,
    const label nCells,
    const scalar initialDeltaT,
    const Switch solveVmWithinODESolver
)
:
    model_(),
    populations_()
{
    if (!cellModel.found("ionicModels"))
    {
        model_ =
            ionicModel::New
            (
                cellModel, nCells, initialDeltaT, solveVmWithinODESolver
            );
        populations_.setSize(1);
        populations_.set(0, new population(model_(), nullptr));
        configure(mesh, cellModel, cellModel, populations_[0], nCells);
        return;
    }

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
        dictionary* memberDictPtr =
            new dictionary
            (
                compositeIonicModel::blockDictionary
                (
                    cellModel, blocksDict, blockNames[k]
                )
            );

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

    model_.reset(compositePtr);
    populations_.setSize(blockNames.size());
    forAll(blockNames, k)
    {
        populations_.set
        (
            k,
            new population(compositePtr->member(k), &compositePtr->points(k))
        );
        configure
        (
            mesh, cellModel, memberDicts[k], populations_[k],
            compositePtr->points(k).size()
        );
    }
}

} // End namespace Foam

// ************************************************************************* //
