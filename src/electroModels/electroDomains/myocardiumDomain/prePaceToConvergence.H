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
    Pace a single ionic cell, with its cell reaction, until its state and
    that of the bound tension model reach a periodic limit cycle.

SourceFiles
    prePaceToConvergence.C
\*---------------------------------------------------------------------------*/

#ifndef prePaceToConvergence_H
#define prePaceToConvergence_H

#include "cellReaction.H"

namespace Foam
{

class activeTensionModel;

//- Pace cell (one point, its own voltage) through reaction until every
//  state, and every state of tension when given, changes by less than the
//  absolute plus relative tolerance for two consecutive beats. Beats are
//  compared every stimulusProtocol().stimPeriodS1, or every
//  beatComparisonInterval when stimPeriodS1 <= SMALL (unpaced,
//  self-beating models). Fatal without convergence within maxBeats.
//  Units: dt in s; stimPeriodS1 and beatComparisonInterval in ms. Returns
//  the number of beats.
label prePaceToConvergence
(
    const ionicModel& cell,
    cellReaction& reaction,
    const activeTensionModel* tension,
    const scalar dt,
    const scalar tolerance,
    const scalar absoluteTolerance,
    const label minBeats,
    const label maxBeats,
    const scalar beatComparisonInterval
);

} // End namespace Foam

#endif

// ************************************************************************* //
