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
#include "prePaceToConvergence.H"
#include "activeTensionModel.H"

namespace
{

//- Settings of a model of the single pre-pacing cell: on the host, since
//  one cell does not fill a device
Foam::dictionary singleCellSettings(const Foam::dictionary& dict)
{
    Foam::dictionary cell(dict);
    cell.set("batchedBackend", Foam::word("host"));
    return cell;
}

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
    const ionicPopulations& populations,
    volScalarField* VmPtr
)
:
    mesh_(mesh),
    VmPtr_(VmPtr),
    dt_(dt),
    populations_(populations.size()),
    nUnits_(0)
{
    forAll(populations_, popI)
    {
        populations_.set(popI, new population(populations[popI]));
        setRegions(populations_[popI]);
    }
}


// * * * * * * * * * * * * * * * * Selectors * * * * * * * * * * * * * * * //

Foam::autoPtr<Foam::myocardiumPrePacing> Foam::myocardiumPrePacing::New
(
    const fvMesh& mesh,
    const fvMesh& myocardiumMesh,
    const scalar dt,
    const ionicPopulations& populations,
    volScalarField* VmPtr
)
{
    if (!prePacingIO::configFor(mesh, word::null).enabled)
    {
        return nullptr;
    }

    return autoPtr<myocardiumPrePacing>
    (
        new myocardiumPrePacing(myocardiumMesh, dt, populations, VmPtr)
    );
}


// * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * * //

void Foam::myocardiumPrePacing::setRegions(population& pop)
{
    const dictionary& cellModel = pop.cells.model.dict();
    pop.hasHeterogeneity = cellModel.found("ionicHeterogeneity");

    if (pop.hasHeterogeneity)
    {
        const dictionary& heterogeneityDict =
            cellModel.subDict("ionicHeterogeneity");
        const word mode
        (
            heterogeneityDict.lookupOrDefault<word>("mode", word::null)
        );

        pop.pureHeterogeneityDict = heterogeneityDict;

        if (mode == "namedRegions")
        {
            // The single cell sits mid-range with no transition blend.
            pop.pureHeterogeneityDict.set("transitionMode", word("hard"));
        }
        else if (mode != "cellZoneRegions")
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

    pop.regions.setSize(pop.cells.regions.size());
    forAll(pop.regions, regionI)
    {
        tissueRegion& region = pop.regions[regionI];
        region.config =
            prePacingIO::configFor(mesh_, pop.cells.regions[regionI].name);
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


Foam::autoPtr<Foam::ionicPopulations>
Foam::myocardiumPrePacing::newSingleCell
(
    const population& pop,
    const label regionI
) const
{
    const tissueRegion& region = pop.regions[regionI];
    const prePacingIO::PrePacingConfig& cfg = region.config;

    // Pacing protocol: prePacingProperties' singleCellStimulus, else the
    // ionic dictionary's own; nstim1 is forced to maxBeats so every beat is
    // paced (its default is a single pulse).
    dictionary modelDict(singleCellSettings(pop.cells.model.dict()));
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
            << pop.cells.regions[regionI].name << "', but no pacing protocol is defined: add a "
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

    autoPtr<ionicPopulations> cellPtr
    (
        new ionicPopulations(modelDict, 1, singleCellDt(region), true)
    );
    ionicModel& model = cellPtr->model();

    if (pop.hasHeterogeneity)
    {
        model.configureIonicHeterogeneity
        (
            scalarField(1, pop.cells.regions[regionI].fieldValue),
            pop.pureHeterogeneityDict
        );
    }

    const PtrList<scalarField>* statesPtr = model.ioStatesPtr();

    if (!statesPtr || statesPtr->size() != 1)
    {
        FatalErrorInFunction
            << "Ionic model '" << model.type() << "' does not expose a "
            << "single-cell state vector; prePacing cannot use it. Remove "
            << "constant/prePacingProperties."
            << exit(FatalError);
    }

    return cellPtr;
}


void Foam::myocardiumPrePacing::seedIonic(const population& pop) const
{
    ionicModel& tissueModel = pop.cells.model;
    const PtrList<scalarField>* statesPtr = tissueModel.ioStatesPtr();

    if (!statesPtr || statesPtr->size() != pop.cells.regionOfPoint.size())
    {
        FatalErrorInFunction
            << "Ionic model '" << tissueModel.type() << "' does not expose "
            << "states for all " << pop.cells.regionOfPoint.size() << " of its "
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

        const autoPtr<ionicPopulations> cellPtr = newSingleCell(pop, regionI);
        const ionicModel& cell = cellPtr->model();
        const label nStates = tissueModel.ioNumStates();
        const char* const* tissueNames = tissueModel.ioStateNames();
        const char* const* cellNames = cell.ioStateNames();

        bool sameLayout =
            nStates == cell.ioNumStates()
         && region.ionicState.size() == nStates
         && tissueNames && cellNames;

        for (label i = 0; sameLayout && i < nStates; ++i)
        {
            sameLayout = (word(tissueNames[i]) == word(cellNames[i]));
        }

        if (!sameLayout)
        {
            FatalErrorInFunction
                << "prePacing single-cell model '" << cell.type()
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

    forAll(pop.cells.regionOfPoint, cellI)
    {
        const label regionI = pop.cells.regionOfPoint[cellI];
        if (pop.regions[regionI].paced)
        {
            states[cellI] = pop.regions[regionI].ionicState;
            if (VmPtr_)
            {
                VmPtr_->primitiveFieldRef()[pop.cells.point(cellI)] =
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

    if (pop.cells.nBlended)
    {
        Info<< "prePacing: " << pop.cells.nBlended << " cells in blend "
            << "transitions start from their dominant region's state."
            << endl;
    }

    forAll(pop.regions, regionI)
    {
        if (pop.regions[regionI].paced)
        {
            Info<< "prePacing: seeded region '"
                << pop.cells.regions[regionI].name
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
                Info<< "prePacing: region '" << pop.cells.regions[regionI].name
                    << "' disabled in constant/prePacingProperties; left at "
                    << "its initial state." << endl;
                continue;
            }

            region.paced = true;

            if (Pstream::myProcNo() != owner(region))
            {
                continue;
            }

            autoPtr<ionicPopulations> cellPtr = newSingleCell(pop, regionI);
            const ionicModel& cell = cellPtr->model();
            cellReaction reaction(cellPtr());

            // An isometric cell: unit stretch, tension computed in place.
            // The tension model keeps a reference to its settings.
            dictionary cellTensionDict;
            autoPtr<activeTensionModel> cellTension;
            const scalarField lambda(1, 1.0);
            scalarField ta(1, 0.0);
            if (tension)
            {
                cellTensionDict = singleCellSettings(tension->dict());
                cellTension = activeTensionModel::New(cellTensionDict, 1);
                cellTension->setElectromechanicalSignalProvider(cell);
                cellTension->validateProvider();
                if
                (
                    !cellTension->states()
                 || cellTension->states()->size() != 1
                )
                {
                    FatalErrorInFunction
                        << "Missing tension states for pre-pacing"
                        << exit(FatalError);
                }
                reaction.bind(cellTension(), options, lambda, ta, false);
            }

            beats[region.unit] =
                prePaceToConvergence
                (
                    cell,
                    reaction,
                    cellTension.get(),
                    singleCellDt(region),
                    cfg.relativeTolerance(cellTension.valid()),
                    cfg.absoluteTolerance,
                    cfg.minBeats,
                    cfg.maxBeats,
                    cfg.beatComparisonInterval
                );

            if (cellTension)
            {
                tensionStates[region.unit] = (*cellTension->states())[0];
            }

            ionicStates[region.unit] = (*cell.ioStatesPtr())[0];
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
            forAll(pop.cells.regionOfPoint, i)
            {
                const tissueRegion& region =
                    pop.regions[pop.cells.regionOfPoint[i]];
                if (region.paced)
                {
                    states[pop.cells.point(i)] = tensionStates[region.unit];
                }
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
        const population& pop = populations_[popI];
        forAll(pop.regions, regionI)
        {
            const tissueRegion& region = pop.regions[regionI];
            if (region.paced)
            {
                Info<< "prePacing: region '" << pop.cells.regions[regionI].name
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
