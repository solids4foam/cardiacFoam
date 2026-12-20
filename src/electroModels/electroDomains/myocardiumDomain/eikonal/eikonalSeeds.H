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

Class
    Foam::eikonalSeeds

Description
    The activation seeds of the eikonal myocardium: the cells of the seed
    boxes, set to time zero, and every cell with a time T >= 0. A seed is
    held at its time in the solve; with first arrival, a seed is released
    while the equation reaches it earlier. The graph pre-population fills
    the other cells with the arrival times of a front at the fastest speed
    of the metric.

SourceFiles
    eikonalSeeds.C
\*---------------------------------------------------------------------------*/

#ifndef eikonalSeeds_H
#define eikonalSeeds_H

#include "fvMatrices.H"
#include "volFields.H"

namespace Foam
{

class eikonalSeeds
{
    volScalarField& T_;

    //- Cells of the seed boxes
    labelList boxCells_;

    //- Seed cells and times
    labelList cells_;
    scalarField times_;

    //- Held state of each seed, and the cells and times held
    boolList held_;
    labelList heldCells_;
    scalarField heldTimes_;

public:

    //- Construct for T with the seed boxes of myocardiumDict
    //  (stimulusLocationMin/Max or stimulusLocationMinList/MaxList), if any
    eikonalSeeds(volScalarField& T, const dictionary& myocardiumDict);

    //- Set the box cells of T to time zero
    void setBoxes();

    //- Collect the seeds, all held; fatal without one
    void collect();

    //- Warn of connected mesh regions with no seed and no fixed-value
    //  boundary face
    void warnUnconstrainedRegions() const;

    //- Fill T from the seeds by graph relaxation at the fastest speed
    //  c0 sqrt(max diag M)
    void prePopulate(const volTensorField& M, const dimensionedScalar& c0);

    //- First arrival: a held seed is released when the equation reaches
    //  it earlier, and a released seed is held again once it activates
    //  later
    void release(const fvScalarMatrix& eqn);

    //- Hold the held seeds in eqn
    void hold(fvScalarMatrix& eqn) const
    {
        eqn.setValues(heldCells_, heldTimes_);
    }

    const scalarField& times() const
    {
        return times_;
    }

    //- Report the seeds and those held
    void report() const;
};

} // End namespace Foam

#endif

// ************************************************************************* //
