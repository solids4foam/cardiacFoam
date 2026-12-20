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

#include "eikonalSeeds.H"
#include "stimulusIO.H"
#include "regionSplit.H"
#include "DynamicList.H"
#include "coupledFvPatchFields.H"

namespace Foam
{

eikonalSeeds::eikonalSeeds(volScalarField& T, const dictionary& myocardiumDict)
:
    T_(T),
    boxCells_(),
    cells_(),
    times_(),
    held_(),
    heldCells_(),
    heldTimes_()
{
    // Optional seed boxes: one (stimulusLocationMin/Max) or several
    // (stimulusLocationMinList/MaxList), read as for the external stimulus.
    // Without a box the activation comes from other seeds, e.g. the
    // junctions of a coupled conduction network; collect() stops if there
    // is no seed at all.
    List<boundBox> stimulusBoxes;
    if
    (
        myocardiumDict.found("stimulusLocationMin")
     || myocardiumDict.found("stimulusLocationMax")
     || myocardiumDict.found("stimulusLocationMinList")
     || myocardiumDict.found("stimulusLocationMaxList")
    )
    {
        stimulusIO::readStimulusBoxes(myocardiumDict, stimulusBoxes);
    }

    labelHashSet stimCellSet;
    const vectorField& centres = T_.mesh().C();

    forAll(stimulusBoxes, boxI)
    {
        label nBoxCells = 0;

        forAll(centres, cellI)
        {
            if (stimulusBoxes[boxI].contains(centres[cellI]))
            {
                stimCellSet.insert(cellI);
                ++nBoxCells;
            }
        }

        Info<< "Eikonal stimulus box " << boxI << " " << stimulusBoxes[boxI]
            << ": " << returnReduce(nBoxCells, sumOp<label>()) << " cells"
            << endl;
    }

    boxCells_ = stimCellSet.sortedToc();
}


void eikonalSeeds::setBoxes()
{
    scalarField& T = T_.primitiveFieldRef();
    forAll(boxCells_, i)
    {
        T[boxCells_[i]] = 0.0;
    }
    T_.correctBoundaryConditions();
}


void eikonalSeeds::collect()
{
    DynamicList<label> cells;
    DynamicList<scalar> values;

    const scalarField& T = T_.primitiveField();

    forAll(T, cellI)
    {
        if (T[cellI] >= 0.0)
        {
            cells.append(cellI);
            values.append(T[cellI]);
        }
    }

    cells_ = cells;
    times_ = values;

    if (returnReduce(cells_.size(), sumOp<label>()) == 0)
    {
        FatalErrorInFunction
            << "The eikonal myocardium has no activation seed: give a seed "
            << "box (stimulusLocationMin/Max or stimulusLocationMinList/"
            << "MaxList) or couple a conduction network whose junctions "
            << "seed the myocardium."
            << exit(FatalError);
    }

    held_ = boolList(cells_.size(), true);
    heldCells_ = cells_;
    heldTimes_ = times_;
}


void eikonalSeeds::warnUnconstrainedRegions() const
{
    const fvMesh& mesh = T_.mesh();
    const regionSplit regions(mesh);

    labelList constrained(regions.nRegions(), Zero);

    for (const label cellI : cells_)
    {
        constrained[regions[cellI]] = 1;
    }

    for (const fvPatchScalarField& patchField : T_.boundaryField())
    {
        if (!patchField.patch().coupled() && patchField.fixesValue())
        {
            for (const label cellI : patchField.patch().faceCells())
            {
                constrained[regions[cellI]] = 1;
            }
        }
    }

    Pstream::listCombineReduce(constrained, maxEqOp<label>());

    label nUnconstrained = 0;
    for (const label c : constrained)
    {
        nUnconstrained += (c == 0);
    }

    if (nUnconstrained)
    {
        WarningInFunction
            << nUnconstrained << " of " << regions.nRegions()
            << " connected regions of mesh '" << mesh.name() << "' have no "
            << "constrained " << T_.name() << " cell or fixed-value "
            << "boundary face"
            << endl;
    }
}


void eikonalSeeds::prePopulate
(
    const volTensorField& M,
    const dimensionedScalar& c0
)
{
    scalarField& T = T_.primitiveFieldRef();

    // Upper-bound CV from the fastest propagation direction of M
    scalar maxMdiag = 0;
    forAll(M, cellI)
    {
        maxMdiag = max(maxMdiag, max(M[cellI].xx(), max(M[cellI].yy(), M[cellI].zz())));
    }
    reduce(maxMdiag, maxOp<scalar>());
    const scalar CV_est = c0.value() * Foam::sqrt(maxMdiag + SMALL);

    // Seed cells keep their constrained values; all others go to GREAT
    forAll(T, cellI) { if (T[cellI] < 0) T[cellI] = GREAT; }
    T_.correctBoundaryConditions();

    // Bellman-Ford relay: propagate minimum arrival time across face connectivity.
    // Each pass reduces T for cells reachable from seeds; parallel-safe because
    // correctBoundaryConditions syncs processor patches after every pass.
    const vectorField& cc = T_.mesh().cellCentres();
    const label nIntFaces  = T_.mesh().nInternalFaces();
    const labelList& own   = T_.mesh().faceOwner();
    const labelList& nei   = T_.mesh().faceNeighbour();

    bool changed = true;
    while (changed)
    {
        changed = false;
        for (label faceI = 0; faceI < nIntFaces; ++faceI)
        {
            const label o = own[faceI];
            const label n = nei[faceI];
            const scalar dt = mag(cc[o] - cc[n]) / CV_est;

            if (T[o] < GREAT/2 && T[o] + dt < T[n]) { T[n] = T[o] + dt; changed = true; }
            if (T[n] < GREAT/2 && T[n] + dt < T[o]) { T[o] = T[n] + dt; changed = true; }
        }

        forAll(T_.boundaryField(), patchI)
        {
            const fvPatchScalarField& pT = T_.boundaryField()[patchI];
            if (pT.coupled())
            {
                const coupledFvPatchScalarField& cpT = refCast<const coupledFvPatchScalarField>(pT);
                tmp<scalarField> tneiT = cpT.patchNeighbourField();
                const scalarField& nT = tneiT();

                const labelUList& faceCells = pT.patch().faceCells();
                tmp<vectorField> tdelta = pT.patch().delta();
                const vectorField& delta = tdelta();

                forAll(faceCells, faceI)
                {
                    const label cellI = faceCells[faceI];
                    const scalar dt = mag(delta[faceI]) / CV_est;

                    if (nT[faceI] < GREAT/2 && nT[faceI] + dt < T[cellI])
                    {
                        T[cellI] = nT[faceI] + dt;
                        changed = true;
                    }
                }
            }
        }

        T_.correctBoundaryConditions();
        reduce(changed, orOp<bool>());
    }

    // Re-enforce exact seed values (BF may have relaxed them from a closer seed)
    forAll(cells_, i) { T[cells_[i]] = times_[i]; }

    // Cells with no path to any seed (disconnected regions) → restore sentinel
    forAll(T, cellI) { if (T[cellI] >= GREAT/2) T[cellI] = -1; }

    T_.correctBoundaryConditions();
}


void eikonalSeeds::release(const fvScalarMatrix& eqn)
{
    const scalarField arrival
    (
        eqn.H()().primitiveField()
       /eqn.A()().primitiveField()
    );
    const scalarField& T = T_.primitiveField();

    // Only an earlier neighbour can reach a cell first; a centred row also
    // sees later cells downstream
    scalarField earliestNeighbour(T.size(), GREAT);
    const labelUList& own = T_.mesh().owner();
    const labelUList& nei = T_.mesh().neighbour();

    forAll(own, faceI)
    {
        earliestNeighbour[own[faceI]] = min(earliestNeighbour[own[faceI]], T[nei[faceI]]);
        earliestNeighbour[nei[faceI]] = min(earliestNeighbour[nei[faceI]], T[own[faceI]]);
    }

    forAll(T_.boundaryField(), patchI)
    {
        const fvPatchScalarField& pT = T_.boundaryField()[patchI];

        if (pT.coupled())
        {
            const scalarField neighbourT(pT.patchNeighbourField());
            const labelUList& faceCells = pT.patch().faceCells();

            forAll(faceCells, faceI)
            {
                earliestNeighbour[faceCells[faceI]] =
                    min(earliestNeighbour[faceCells[faceI]], neighbourT[faceI]);
            }
        }
    }

    DynamicList<label> cells(cells_.size());
    DynamicList<scalar> times(cells_.size());

    forAll(cells_, i)
    {
        const label cellI = cells_[i];

        held_[i] =
            held_[i]
          ? arrival[cellI] >= times_[i] || earliestNeighbour[cellI] >= times_[i]
          : T[cellI] >= times_[i];

        if (held_[i])
        {
            cells.append(cellI);
            times.append(times_[i]);
        }
    }

    heldCells_ = cells;
    heldTimes_ = times;
}


void eikonalSeeds::report() const
{
    Info<< "Activation seeds: " << returnReduce(cells_.size(), sumOp<label>())
        << " cells, " << returnReduce(heldCells_.size(), sumOp<label>())
        << " held, the equation reaches the others first" << endl;
}

} // End namespace Foam

// ************************************************************************* //
