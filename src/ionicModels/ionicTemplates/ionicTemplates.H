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

Namespace
    Foam::ionicTemplates

Description
    Single-cell templates of Vm and Cai, one per ionic-heterogeneity region,
    made by pacing single cells of the case's ionicModel. A cell activated at
    time tau follows its region templates at t - tau.

SourceFiles
    ionicTemplates.C

Author
    Simao Nieto de Castro, UCD.
\*---------------------------------------------------------------------------*/

#ifndef ionicTemplates_H
#define ionicTemplates_H

#include "scalarField.H"
#include "word.H"
#include "dictionary.H"
#include "List.H"
#include "fvMesh.H"

namespace Foam
{
namespace ionicTemplates
{

//- Time zero is the steepest upstroke of the final S1 beat.
struct DynamicTemplate
{
    word name;              // region, or block and region, or block
    word block;             // ionicModels block, empty without blocks
    scalarField times;      // s; 0 = steepest upstroke
    scalarField valuesMv;   // mV, direct ionicModel::signal(VM) output
    scalarField valuesCai;  // mM, direct ionicModel::signal(CAI) output; empty without Cai
};

//- One template per region; regionStates seeds each region's cell from its single-cell state file; an empty heterogeneityDict with uniformName gives one template named uniformName
List<DynamicTemplate> generatePersonalizedTemplates
(
    const dictionary& ionicModelConfig,
    const dictionary& heterogeneityDict,
    label nBeats,
    scalar captureDuration,
    scalar dt,
    const dictionary* regionStates = nullptr,
    const fileName& stateRoot = fileName::null,
    const word& uniformName = word::null
);

//- Keys and controls of a personalizedTemplates dictionary
void checkControls(const dictionary& templatesDict);

//- nBeats, 1 by default when regionStates is given
label templateBeats(const dictionary& templatesDict);

//- Templates from a personalizedTemplates dictionary; an empty heterogeneityDict with uniformName gives one template named uniformName
List<DynamicTemplate> generate
(
    const dictionary& templatesDict,
    const dictionary& heterogeneityDict,
    const Time& runTime,
    const word& uniformName = word::null
);

//- Per-cell weight of each region, index-aligned with the templates; with selected, zero outside the selected cells
List<scalarField> regionWeights
(
    const fvMesh& mesh,
    const dictionary& heterogeneityDict,
    const boolList& selected = boolList()
);

//- Templates of a templates dictionary and the per-cell weight of each, index-aligned; with ionicModels, each block's templates are weighted on its own cells; heterogeneityPtr is the ionicHeterogeneity of the case, nullptr when there is none
void generateWithWeights
(
    const fvMesh& mesh,
    const dictionary& templatesDict,
    const dictionary* heterogeneityPtr,
    List<DynamicTemplate>& templates,
    List<scalarField>& weights
);

} // End namespace ionicTemplates
} // End namespace Foam

#endif

// ************************************************************************* //
