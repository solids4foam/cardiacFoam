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

#include "compositeIonicModel.H"
#include "fvMesh.H"
#include "volFields.H"
#include "DynamicList.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(compositeIonicModel, 0);
}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void Foam::compositeIonicModel::gather
(
    const scalarField& full,
    const label k,
    scalarField& part
) const
{
    const labelList& pts = points_[k];
    forAll(pts, j)
    {
        part[j] = full[pts[j]];
    }
}


void Foam::compositeIonicModel::scatter
(
    const scalarField& part,
    const label k,
    scalarField& full
) const
{
    const labelList& pts = points_[k];
    forAll(pts, j)
    {
        full[pts[j]] = part[j];
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::compositeIonicModel::compositeIonicModel
(
    const dictionary& dict,
    const wordList& blockNames,
    const UPtrList<const dictionary>& memberDicts,
    const labelList& blockOfPoint,
    const scalar initialDeltaT,
    const Switch solveVmWithinODESolver
)
:
    ionicModel(dict, blockOfPoint.size(), initialDeltaT, solveVmWithinODESolver),
    blockNames_(blockNames),
    models_(blockNames.size()),
    points_(blockNames.size()),
    blockOf_(blockOfPoint),
    localOf_(blockOfPoint.size(), -1),
    VmBuf_(blockNames.size()),
    ImBuf_(blockNames.size()),
    rateBuf_(blockNames.size()),
    exportBuf_(blockNames.size())
{
    if (blockNames_.empty() || memberDicts.size() != blockNames_.size())
    {
        FatalErrorInFunction
            << "Needs one member dictionary per block: " << blockNames_.size()
            << " blocks, " << memberDicts.size() << " dictionaries."
            << exit(FatalError);
    }

    labelList nPoints(blockNames_.size(), Zero);

    forAll(blockOf_, i)
    {
        const label k = blockOf_[i];

        if (k < 0 || k >= blockNames_.size())
        {
            FatalErrorInFunction
                << "Integration point " << i << " has block " << k
                << ", outside 0.." << blockNames_.size() - 1 << "."
                << exit(FatalError);
        }

        localOf_[i] = nPoints[k]++;
    }

    forAll(points_, k)
    {
        points_[k].setSize(nPoints[k]);
    }

    forAll(blockOf_, i)
    {
        points_[blockOf_[i]][localOf_[i]] = i;
    }

    forAll(blockNames_, k)
    {
        models_.set
        (
            k,
            ionicModel::New
            (
                memberDicts[k], nPoints[k], initialDeltaT,
                solveVmWithinODESolver
            )
        );

        models_[k].setRestartStateName
        (
            IOobject::groupName(models_[k].restartStateName(), blockNames_[k])
        );

        VmBuf_.set(k, new scalarField(nPoints[k], Zero));
        ImBuf_.set(k, new scalarField(nPoints[k], Zero));
        rateBuf_.set(k, new scalarField(nPoints[k], Zero));
    }
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::wordList Foam::compositeIonicModel::blockNames
(
    const dictionary& blocksDict
)
{
    DynamicList<word> names;
    for (const entry& e : blocksDict)
    {
        if (e.isDict())
        {
            names.append(e.keyword());
        }
    }
    wordList result(std::move(names));

    if (result.empty())
    {
        FatalIOErrorInFunction(blocksDict)
            << blocksDict.dictName() << " has no blocks." << exit(FatalIOError);
    }

    return result;
}


Foam::dictionary Foam::compositeIonicModel::blockDictionary
(
    const dictionary& shared,
    const dictionary& blocksDict,
    const word& name
)
{
    dictionary blockDict(shared);
    blockDict.remove("ionicModels");
    const dictionary& region = blocksDict.subDict(name);
    if (region.found("ODESolver")) blockDict.remove("ODESolver");
    blockDict.merge(region);
    blockDict.remove("cellZone");
    blockDict.remove("field");
    blockDict.remove("range");

    return blockDict;
}


Foam::labelList Foam::compositeIonicModel::cellBlocks
(
    const fvMesh& mesh,
    const dictionary& blocksDict,
    const wordList& blockNames
)
{
    labelList fullBlock(mesh.nCells(), -1);

    auto claim = [&](const label celli, const label k)
    {
        if (fullBlock[celli] >= 0)
        {
            FatalErrorInFunction
                << blocksDict.dictName() << ": cell " << celli
                << " belongs to blocks '"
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
                << blocksDict.dictName() << " block '" << blockNames[k]
                << "' needs either "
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
                    << blocksDict.dictName() << " block '" << blockNames[k]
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
                    << blocksDict.dictName() << " block '" << blockNames[k]
                    << "': range must be two values (min max) "
                    << "with min <= max, got "
                    << range << exit(FatalIOError);
            }

            const word fieldName(blockDict.get<word>("field"));

            const volScalarField field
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

            forAll(field, celli)
            {
                if (field[celli] >= range[0] && field[celli] <= range[1])
                {
                    claim(celli, k);
                }
            }
        }
    }

    return fullBlock;
}


void Foam::compositeIonicModel::checkAllAssigned
(
    const labelUList& blockOfCell,
    const dictionary& blocksDict
)
{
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
            << blocksDict.dictName() << ": " << nUnassigned
            << " myocardium cells belong to no block." << exit(FatalError);
    }
}


void Foam::compositeIonicModel::solveODE
(
    const scalar stepStartTime,
    const scalar deltaT,
    const scalarField& Vm,
    scalarField& Im
)
{
    forAll(models_, k)
    {
        ionicModel& model = models_[k];

        gather(Vm, k, VmBuf_[k]);

        if (hasVmRate())
        {
            scalarField& rate = rateBuf_[k];
            const labelList& pts = points_[k];
            forAll(pts, j)
            {
                rate[j] = VmRateSI(pts[j]);
            }
            model.setVmRate(rate);
        }

        model.advanceReaction(stepStartTime, deltaT, VmBuf_[k], ImBuf_[k]);

        scatter(ImBuf_[k], k, Im);
    }
}


bool Foam::compositeIonicModel::supportsVmRateCoupling() const
{
    forAll(models_, k)
    {
        if (!models_[k].supportsVmRateCoupling())
        {
            return false;
        }
    }
    return true;
}


bool Foam::compositeIonicModel::supportsIonicCurrentEvaluation() const
{
    forAll(models_, k)
    {
        if (!models_[k].supportsIonicCurrentEvaluation())
        {
            return false;
        }
    }
    return true;
}


void Foam::compositeIonicModel::evaluateIonicCurrent
(
    const scalar t,
    const scalarField& Vm,
    scalarField& Im
)
{
    forAll(models_, k)
    {
        gather(Vm, k, VmBuf_[k]);
        models_[k].evaluateIonicCurrent(t, VmBuf_[k], ImBuf_[k]);
        scatter(ImBuf_[k], k, Im);
    }
}


bool Foam::compositeIonicModel::hasActiveStimulus() const
{
    forAll(models_, k)
    {
        if (models_[k].hasActiveStimulus())
        {
            return true;
        }
    }
    return false;
}


bool Foam::compositeIonicModel::hasSignal(CouplingSignal s) const
{
    forAll(models_, k)
    {
        if (!models_[k].hasSignal(s))
        {
            return false;
        }
    }
    return true;
}


Foam::scalar Foam::compositeIonicModel::signal
(
    label i,
    CouplingSignal s
) const
{
    return models_[blockOf_[i]].signal(localOf_[i], s);
}


bool Foam::compositeIonicModel::supportsRestartState() const
{
    forAll(models_, k)
    {
        if (!models_[k].supportsRestartState())
        {
            return false;
        }
    }
    return true;
}


bool Foam::compositeIonicModel::readRestartState(const fvMesh& mesh)
{
    label nWithPoints = 0;
    label nLoaded = 0;

    forAll(models_, k)
    {
        if (points_[k].empty())
        {
            continue;
        }

        ++nWithPoints;

        if (models_[k].readRestartState(mesh))
        {
            ++nLoaded;
            checkBlockCells(mesh, k);
        }
    }

    if (nLoaded == 0)
    {
        return false;
    }

    if (nLoaded != nWithPoints)
    {
        FatalErrorInFunction
            << "Restart state found for " << nLoaded << " of " << nWithPoints
            << " blocks of " << blockNames_ << "." << exit(FatalError);
    }

    return true;
}


void Foam::compositeIonicModel::checkBlockCells
(
    const fvMesh& mesh,
    const label k
) const
{
    const fileName cellsPath
    (
        restartStateIO::path(mesh, restartStateIO::blockCellsName(blockNames_[k]))
    );
    if (!isFile(cellsPath))
    {
        return;
    }
    if (restartStateIO::readBlockCells(cellsPath) != points_[k])
    {
        FatalErrorInFunction
            << cellsPath << " lists other cells than block "
            << blockNames_[k] << " holds: its restart state was written for "
            << "other blocks or another decomposition." << exit(FatalError);
    }
}


void Foam::compositeIonicModel::writeRestartState(const fvMesh& mesh) const
{
    forAll(models_, k)
    {
        models_[k].writeRestartState(mesh);
        restartStateIO::writeBlockCells
        (
            restartStateIO::path(mesh, restartStateIO::blockCellsName(blockNames_[k])),
            points_[k]
        );
    }
}


void Foam::compositeIonicModel::refreshRestartState
(
    const scalar t,
    const scalarField& Vm
)
{
    forAll(models_, k)
    {
        gather(Vm, k, VmBuf_[k]);
        models_[k].refreshRestartState(t, VmBuf_[k]);
    }
}


bool Foam::compositeIonicModel::VmFromState(scalarField& Vm) const
{
    forAll(models_, k)
    {
        if (!models_[k].VmFromState(VmBuf_[k]))
        {
            return false;
        }
    }

    forAll(models_, k)
    {
        scatter(VmBuf_[k], k, Vm);
    }

    return true;
}


Foam::wordList Foam::compositeIonicModel::exportedFieldNames() const
{
    DynamicList<word> names;

    forAll(models_, k)
    {
        for (const word& name : models_[k].exportedFieldNames())
        {
            if (!names.found(name))
            {
                names.append(name);
            }
        }
    }

    return wordList(std::move(names));
}


void Foam::compositeIonicModel::exportStates
(
    PtrList<volScalarField>& outFields
)
{
    const wordList names = exportedFieldNames();

    if (outFields.size() != names.size())
    {
        FatalErrorInFunction
            << "Mismatch between exported variables (" << names.size()
            << ") and allocated output fields (" << outFields.size() << ")."
            << exit(FatalError);
    }

    forAll(outFields, f)
    {
        outFields[f].primitiveFieldRef() = Zero;
    }

    forAll(models_, k)
    {
        const wordList memberNames = models_[k].exportedFieldNames();

        if (memberNames.empty())
        {
            continue;
        }

        PtrList<volScalarField>& buf = exportBuf_[k];

        if (buf.empty())
        {
            buf.setSize(memberNames.size());

            forAll(memberNames, n)
            {
                const volScalarField& out = outFields[names.find(memberNames[n])];

                buf.set
                (
                    n,
                    new volScalarField
                    (
                        IOobject
                        (
                            IOobject::groupName(out.name(), blockNames_[k]),
                            out.instance(),
                            out.db(),
                            IOobject::NO_READ,
                            IOobject::NO_WRITE,
                            IOobject::NO_REGISTER
                        ),
                        out
                    )
                );
            }
        }

        models_[k].exportStates(buf);

        const labelList& pts = points_[k];

        forAll(memberNames, n)
        {
            scalarField& out =
                outFields[names.find(memberNames[n])].primitiveFieldRef();
            const scalarField& values = buf[n];

            forAll(pts, j)
            {
                out[pts[j]] = values[j];
            }
        }
    }

    forAll(outFields, f)
    {
        outFields[f].correctBoundaryConditions();
    }
}


void Foam::compositeIonicModel::exportFields
(
    const wordList&,
    PtrList<volScalarField>&
) const
{
    FatalErrorInFunction
        << "An ionicModels domain does not transfer fields to a "
        << "verification model." << exit(FatalError);
}


void Foam::compositeIonicModel::configureIonicHeterogeneity
(
    const scalarField&,
    const dictionary&
)
{
    FatalErrorInFunction
        << "ionicHeterogeneity belongs inside an ionicModels block."
        << exit(FatalError);
}


void Foam::compositeIonicModel::configureGradientAxisHeterogeneity
(
    const scalarField&,
    const dictionary&
)
{
    FatalErrorInFunction
        << "gradientAxes belong inside an ionicModels block."
        << exit(FatalError);
}


// ************************************************************************* //
