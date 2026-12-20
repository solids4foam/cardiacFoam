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

Description
    Utilities for transmural heterogeneity weights
    (endo / M-cell / epi) and apex-to-base gradient scaling
    for spatially varying ionic properties.

Author
    Simao Nieto de Castro, UCD.
\*---------------------------------------------------------------------------*/

#ifndef ionicHeterogeneity_H
#define ionicHeterogeneity_H

#include "scalar.H"
#include "word.H"
#include "List.H"
#include "dictionary.H"
#include "labelList.H"

namespace Foam
{

class fvMesh;

namespace ionicHeterogeneity
{

//- Validate a gradientAxes axis's scalingMin/scalingMax/variables.
void validateGradientAxisConfig
(
    const word& axisName,
    scalar scalingMin,
    scalar scalingMax,
    const wordList& variables,
    const word& modelType
);

struct NamedFieldRegion
{
    word name;
    scalar rangeMin;
    scalar rangeMax;

    //- Explicit tissue baseline this region resolves to via
    //  constantsForTissue()/initialStatesForTissue(). If the region name
    //  differs from the baseline, ionicConstantOverrides.<name> is layered
    //  on top. One of: epicardialCells, mCells, endocardialCells, myocyte.
    //  Defaults to the region's own name only when that name is one of
    //  the three anatomical names; any other region name must declare
    //  'baseline' explicitly, or parsing fatals.
    word baseline;
};

struct NamedCellZoneRegion
{
    word name;
    word cellZone;
    word baseline;
};

struct NamedRegionWeight
{
    word name;
    scalar weight;
};

//- Parse an open dictionary of {name: {range (min max); baseline <word>;}}
//  entries into a list sorted by rangeMin. 'baseline' is required for any
//  region name that is not itself one of epicardialCells/mCells/
//  endocardialCells (see NamedFieldRegion::baseline); when given it must
//  be one of epicardialCells/mCells/endocardialCells/myocyte.
//  Fatals if any region is named 'global', if any region is missing
//  'range', if a range is malformed, if fewer than two regions are
//  declared, if a non-anatomical region name is missing 'baseline', if
//  'baseline' is not a supported tissue name, or if the sorted regions
//  do not tile [0,1] contiguously with no gaps/overlaps — including at
//  the edges: the first region's rangeMin must be exactly 0 and the last
//  region's rangeMax must be exactly 1 (within SMALL).
List<NamedFieldRegion> parseNamedFieldRegions(const dictionary& regionsDict);

//- Parse an open dictionary of {name: {cellZone <word>; baseline <word>;}}
//  entries. 'baseline' follows the same required-unless-anatomical rule
//  as NamedFieldRegion. Fatals if any region is missing 'cellZone'.
List<NamedCellZoneRegion> parseNamedCellZoneRegions(const dictionary& regionsDict);

//- Region of every mesh cell from the cellZone of each region of an
//  ionicHeterogeneity of mode cellZoneRegions, -1 for a cell in none.
//  Fatals on a missing zone or a cell claimed twice.
labelList cellZoneRegionOfCell
(
    const fvMesh& mesh,
    const dictionary& regionsDict
);

//- Per-cell region weights (sum to 1) for field value t against a
//  pre-sorted, contiguous region list. transitionWidth <= SMALL or
//  transitionMode "hard" gives a single region with weight 1.
List<NamedRegionWeight> namedRegionWeightsAt
(
    scalar t,
    const List<NamedFieldRegion>& regions,
    scalar transitionWidth,
    const word& smoothing,
    const word& transitionMode
);

scalar smoothingWeight(scalar x, const word& smoothing);

scalar apexBaseScale
(
    scalar d,
    scalar beta,
    scalar scalingMin,
    scalar scalingMax
);

} // End namespace ionicHeterogeneity
} // End namespace Foam

#endif

// ************************************************************************* //
