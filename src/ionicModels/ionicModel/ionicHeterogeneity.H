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

    //- Tissue baseline of the region; ionicConstantOverrides.<name> is layered
    //  on it when the region name differs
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

//- Parse {name: {range (min max); baseline <word>;}} entries, sorted by
//  range; fatal unless they tile [0,1]
List<NamedFieldRegion> parseNamedFieldRegions(const dictionary& regionsDict);

//- Parse {name: {cellZone <word>; baseline <word>;}} entries
List<NamedCellZoneRegion> parseNamedCellZoneRegions(const dictionary& regionsDict);

//- Region of every mesh cell from the cellZoneRegions of ionicHeterogeneity,
//  -1 for none; fatal on a missing zone or a cell claimed twice
labelList cellZoneRegionOfCell
(
    const fvMesh& mesh,
    const dictionary& regionsDict
);

//- Region weights (sum 1) at field value t; one region of weight 1 when hard
//  or transitionWidth <= SMALL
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
