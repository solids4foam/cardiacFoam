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

#include "myocardiumPrePacing.H"
#include "cellModelAssembly.H"
#include "activeTensionModel.H"
#include "ionicHeterogeneity.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(myocardiumPrePacing, 0);
}

namespace
{

//- Keep the entry of the processor that computed it
struct takeComputed
{
    void operator()(Foam::scalarField& x, const Foam::scalarField& y) const
    {
        if (x.empty())
        {
            x = y;
        }
    }
};

} // End anonymous namespace


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::myocardiumPrePacing::myocardiumPrePacing
(
    const fvMesh& mesh,
    const scalar dt,
    ionicModel& tissue,
    const List<scalarField>& heterogeneityFieldValues,
    volScalarField* VmPtr
)
:
    regIOobject
    (
        IOobject
        (
            typeName,
            mesh.time().constant(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        )
    ),
    mesh_(mesh),
    VmPtr_(VmPtr),
    dt_(dt),
    populations_(),
    nUnits_(0)
{
    tissue.visitPopulations
    (
        [this](ionicModel& model, const labelList* points)
        {
            populations_.append(new population(model, points));
        }
    );

    if (heterogeneityFieldValues.size() != populations_.size())
    {
        FatalErrorInFunction
            << "prePacing needs the ionicHeterogeneity field values of all "
            << populations_.size() << " ionic populations, got "
            << heterogeneityFieldValues.size() << "."
            << exit(FatalError);
    }

    forAll(populations_, popI)
    {
        setRegions(populations_[popI], heterogeneityFieldValues[popI]);
    }
}


// * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * * //

void Foam::myocardiumPrePacing::setRegions
(
    population& pop,
    const scalarField& fieldValues
)
{
    const dictionary& cellModel = pop.model.dict();
    const label nCells = pop.points ? pop.points->size() : mesh_.nCells();

    pop.regions.setSize(1);
    pop.regions[0].name = cellModel.lookupOrDefault<word>("tissue", "myocyte");
    pop.cellRegion.setSize(nCells, 0);
    pop.hasHeterogeneity = cellModel.found("ionicHeterogeneity");

    if (pop.hasHeterogeneity)
    {
        const dictionary& heterogeneityDict =
            cellModel.subDict("ionicHeterogeneity");
        const word mode
        (
            heterogeneityDict.lookupOrDefault<word>("mode", word::null)
        );

        if (fieldValues.size() != nCells)
        {
            FatalErrorInFunction
                << "prePacing needs the ionicHeterogeneity field value of "
                << "all " << nCells << " cells of ionic model '"
                << pop.model.type() << "'."
                << exit(FatalError);
        }

        pop.pureHeterogeneityDict = heterogeneityDict;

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

            forAll(pop.cellRegion, cellI)
            {
                pop.cellRegion[cellI] = label(round(fieldValues[cellI]));
            }
        }
        else if (mode == "namedRegions")
        {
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
                heterogeneityDict.lookupOrDefault<word>
                (
                    "transitionMode", "hard"
                )
            );
            const scalar transitionWidth =
                heterogeneityDict.lookupOrDefault<scalar>
                (
                    "transitionWidth", 0.0
                );
            const word smoothing
            (
                heterogeneityDict.lookupOrDefault<word>
                (
                    "smoothing", "smoothstep"
                )
            );

            forAll(pop.cellRegion, cellI)
            {
                const scalar t =
                    min(max(fieldValues[cellI], scalar(0.0)), scalar(1.0));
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

                pop.cellRegion[cellI] =
                    regionNames.find(weights[dominant].name);
                if (weights.size() > 1)
                {
                    ++pop.nBlendedCells;
                }
            }

            // The single cell sits mid-range with no transition blend.
            pop.pureHeterogeneityDict.set("transitionMode", word("hard"));
        }
        else
        {
            FatalErrorInFunction
                << "constant/prePacingProperties enables prePacing, but "
                << "ionicHeterogeneity mode '" << mode << "' is not "
                << "supported. Supported: namedRegions, cellZoneRegions."
                << exit(FatalError);
        }

        if (heterogeneityDict.found("gradientAxes"))
        {
            Info<< "prePacing: gradientAxes scaling is applied to the "
                << "tissue only; cells start from their main tissue's "
                << "pre-paced state." << endl;
        }
    }

    forAll(pop.regions, regionI)
    {
        tissueRegion& region = pop.regions[regionI];
        region.config = prePacingIO::configFor(mesh_, region.name);
        region.unit = nUnits_++;
    }
}


Foam::scalar Foam::myocardiumPrePacing::singleCellDt
(
    const tissueRegion& region
) const
{
    const scalar deltaT = region.config.deltaT;
    return deltaT > 0 ? deltaT : dt_;
}


Foam::autoPtr<Foam::ionicModel> Foam::myocardiumPrePacing::newSingleCell
(
    const population& pop,
    const tissueRegion& region
) const
{
    const prePacingIO::PrePacingConfig& cfg = region.config;

    // Pacing protocol: prePacingProperties' singleCellStimulus, else the
    // ionic dictionary's own; nstim1 is forced to maxBeats so every beat is
    // paced (its default is a single pulse).
    dictionary modelDict(pop.model.dict());
    if (cfg.hasSingleCellStimulus)
    {
        modelDict.set("singleCellStimulus", cfg.singleCellStimulus);
    }

    if (modelDict.isDict("singleCellStimulus"))
    {
        dictionary stimDict(modelDict.subDict("singleCellStimulus"));
        stimDict.set("nstim1", cfg.maxBeats);
        modelDict.set("singleCellStimulus", stimDict);
    }
    else if (!cfg.beatComparisonIntervalSet)
    {
        FatalErrorInFunction
            << "constant/prePacingProperties enables prePacing for region '"
            << region.name << "', but no pacing protocol is defined: add a "
            << "'singleCellStimulus' sub-dictionary (stim_start, "
            << "stim_period_S1, stim_duration, stim_amplitude; ms) to "
            << "constant/prePacingProperties. For a self-beating model left "
            << "unpaced, set 'beatComparisonInterval' (ms, its own beat "
            << "period) explicitly instead."
            << exit(FatalError);
    }

    if (!cfg.singleCellIonicModel.empty())
    {
        modelDict.set("ionicModel", cfg.singleCellIonicModel);
    }
    if (!cfg.odeSolver.empty())
    {
        modelDict.set("ODESolver", cfg.odeSolver);
    }

    autoPtr<ionicModel> modelPtr =
        ionicModel::New(modelDict, 1, singleCellDt(region), true);

    if (pop.hasHeterogeneity)
    {
        modelPtr->configureIonicHeterogeneity
        (
            scalarField(1, region.fieldValue),
            pop.pureHeterogeneityDict
        );
    }

    const PtrList<scalarField>* statesPtr = modelPtr->ioStatesPtr();

    if (!statesPtr || statesPtr->size() != 1)
    {
        FatalErrorInFunction
            << "Ionic model '" << modelPtr->type() << "' does not expose a "
            << "single-cell state vector; prePacing cannot use it. Remove "
            << "constant/prePacingProperties."
            << exit(FatalError);
    }

    return modelPtr;
}


void Foam::myocardiumPrePacing::seedIonic(const population& pop) const
{
    ionicModel& tissueModel = pop.model;
    const PtrList<scalarField>* statesPtr = tissueModel.ioStatesPtr();

    if (!statesPtr || statesPtr->size() != pop.cellRegion.size())
    {
        FatalErrorInFunction
            << "Ionic model '" << tissueModel.type() << "' does not expose "
            << "states for all " << pop.cellRegion.size() << " of its "
            << "cells; prePacing cannot seed it. Remove "
            << "constant/prePacingProperties."
            << exit(FatalError);
    }

    // The single-cell model (possibly a batched twin) must share the
    // tissue model's state layout.
    forAll(pop.regions, regionI)
    {
        const tissueRegion& region = pop.regions[regionI];
        if (!region.paced)
        {
            continue;
        }

        const autoPtr<ionicModel> cellPtr = newSingleCell(pop, region);
        const label nStates = tissueModel.ioNumStates();
        const char* const* tissueNames = tissueModel.ioStateNames();
        const char* const* cellNames = cellPtr->ioStateNames();

        bool sameLayout =
            nStates == cellPtr->ioNumStates()
         && region.ionicState.size() == nStates
         && tissueNames && cellNames;

        for (label i = 0; sameLayout && i < nStates; ++i)
        {
            sameLayout = (word(tissueNames[i]) == word(cellNames[i]));
        }

        if (!sameLayout)
        {
            FatalErrorInFunction
                << "prePacing single-cell model '" << cellPtr->type()
                << "' does not share the state layout of the tissue model '"
                << tissueModel.type() << "'; its states cannot seed the "
                << "tissue. Use a singleCellIonicModel with identical states "
                << "in constant/prePacingProperties."
                << exit(FatalError);
        }
        break;
    }

    const ionicModelIO::VmTransform transform = tissueModel.ioVmTransform();

    scalarField seedVmMv(pop.regions.size(), 0.0);
    forAll(pop.regions, regionI)
    {
        const tissueRegion& region = pop.regions[regionI];
        if (region.paced)
        {
            seedVmMv[regionI] =
                transform ? transform(region.ionicState) : region.ionicState[0];
        }
    }

    labelList regionCellCount(pop.regions.size(), 0);
    List<scalarField> states(*statesPtr);

    forAll(pop.cellRegion, cellI)
    {
        const label regionI = pop.cellRegion[cellI];
        if (pop.regions[regionI].paced)
        {
            states[cellI] = pop.regions[regionI].ionicState;
            if (VmPtr_)
            {
                VmPtr_->primitiveFieldRef()[pop.point(cellI)] =
                    seedVmMv[regionI]*1e-3;
            }
            ++regionCellCount[regionI];
        }
    }

    if (!tissueModel.setStates(states))
    {
        FatalErrorInFunction
            << "Ionic model '" << tissueModel.type() << "' does not accept "
            << "seeded states; prePacing cannot seed it."
            << exit(FatalError);
    }

    if (pop.nBlendedCells)
    {
        Info<< "prePacing: " << pop.nBlendedCells << " cells in blend "
            << "transitions start from their dominant region's state."
            << endl;
    }

    forAll(pop.regions, regionI)
    {
        if (pop.regions[regionI].paced)
        {
            Info<< "prePacing: seeded region '" << pop.regions[regionI].name
                << "' (" << regionCellCount[regionI] << " cells) from a "
                << "converged single-cell " << tissueModel.type()
                << " state, Vm = " << seedVmMv[regionI] << " mV." << endl;
        }
    }
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::myocardiumPrePacing::pace
(
    activeTensionModel* tension,
    const dictionary& options
)
{
    class isometricCell : public prePacingCoupling
    {
        ionicModel& ionic_;
        autoPtr<activeTensionModel> tension_;
        cellModelAssembly::reactionBlocks blocks_;
        const scalarField lambda_;
        scalarField ta_;

    public:
        isometricCell
        (
            ionicModel& ionic, const dictionary& properties, const dictionary& settings
        )
        :
            ionic_(ionic),
            tension_(activeTensionModel::New(properties, 1)),
            lambda_(1, 1.0),
            ta_(1, 0.0)
        {
            tension_->setElectromechanicalSignalProvider(ionic_);
            tension_->validateProvider();
            if (!tension_->states() || tension_->states()->size() != 1)
            {
                FatalErrorInFunction << "Missing tension states for pre-pacing"
                    << exit(FatalError);
            }
            cellModelAssembly::mountReaction
            (
                ionic_, tension_(), settings, blocks_
            );
        }

        void advance(scalar t, scalar dt, scalarField& Vm, scalarField& Im) override
        {
            cellModelAssembly::advanceReaction
            (
                blocks_, ionic_, tension_(), t, dt, Vm, Im, lambda_, ta_
            );
        }

        scalarField state() const override
        {
            return (*tension_->states())[0];
        }
    };

    List<scalarField> ionicStates(nUnits_);
    List<scalarField> tensionStates(nUnits_);
    labelList beats(nUnits_, 0);

    forAll(populations_, popI)
    {
        population& pop = populations_[popI];

        forAll(pop.regions, regionI)
        {
            tissueRegion& region = pop.regions[regionI];
            const prePacingIO::PrePacingConfig& cfg = region.config;

            if (!cfg.enabled)
            {
                Info<< "prePacing: region '" << region.name
                    << "' disabled in constant/prePacingProperties; left at "
                    << "its initial state." << endl;
                continue;
            }

            region.paced = true;

            if (Pstream::myProcNo() != owner(region))
            {
                continue;
            }

            autoPtr<ionicModel> cellPtr = newSingleCell(pop, region);

            autoPtr<isometricCell> coupled;
            if (tension)
            {
                coupled.reset
                (
                    new isometricCell(cellPtr(), tension->dict(), options)
                );
            }

            beats[region.unit] =
                cellPtr->prePaceToConvergence
                (
                    singleCellDt(region),
                    cfg.relativeTolerance(coupled.valid()),
                    cfg.absoluteTolerance,
                    cfg.minBeats,
                    cfg.maxBeats,
                    cfg.beatComparisonInterval,
                    coupled.get()
                );

            if (coupled) tensionStates[region.unit] = coupled->state();

            ionicStates[region.unit] = (*cellPtr->ioStatesPtr())[0];
        }
    }

    Pstream::listCombineReduce(ionicStates, takeComputed());
    Pstream::listCombineReduce(beats, maxEqOp<label>());

    forAll(populations_, popI)
    {
        for (tissueRegion& region : populations_[popI].regions)
        {
            region.ionicState = ionicStates[region.unit];
        }
    }

    if (tension)
    {
        Pstream::listCombineReduce(tensionStates, takeComputed());
        const auto* initial = tension->states();
        if (!initial || initial->size() != mesh_.nCells())
        {
            FatalErrorInFunction << "Missing tissue tension states for pre-pacing"
                << exit(FatalError);
        }
        List<scalarField> states(*initial);
        forAll(populations_, popI)
        {
            const population& pop = populations_[popI];
            forAll(pop.cellRegion, i)
            {
                const tissueRegion& region = pop.regions[pop.cellRegion[i]];
                if (region.paced) states[pop.point(i)] = tensionStates[region.unit];
            }
        }
        if (!tension->setStates(states))
        {
            FatalErrorInFunction << "Cannot seed pre-paced tension states"
                << exit(FatalError);
        }
    }

    forAll(populations_, popI)
    {
        for (const tissueRegion& region : populations_[popI].regions)
        {
            if (region.paced)
            {
                Info<< "prePacing: region '" << region.name
                    << "' converged after " << beats[region.unit] << " beats";
                if (Pstream::parRun())
                {
                    Info<< " (processor " << owner(region) << ")";
                }
                Info<< endl;
            }
        }
    }

    forAll(populations_, popI)
    {
        seedIonic(populations_[popI]);
    }
    if (VmPtr_)
    {
        VmPtr_->correctBoundaryConditions();
    }
}


// ************************************************************************* //
