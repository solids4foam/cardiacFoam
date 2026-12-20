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
    Foam::ionicPopulations

Description
    The single builder and owner of the ionic populations of a domain: each
    ionic model with its points and the main tissue of every point.

    From ionicProperties: one ionicModel, or one model per ionicModels block
    on that block's cells, each with its ionicHeterogeneity. A model read
    from a dictionary alone is one population of one tissue.

SourceFiles
    ionicPopulations.C
\*---------------------------------------------------------------------------*/

#ifndef ionicPopulations_H
#define ionicPopulations_H

#include "ionicModel.H"
#include "PtrList.H"

namespace Foam
{

class fvMesh;

class ionicPopulations
{
public:

    //- A main tissue: a heterogeneity region, or the model's tissue
    struct tissueRegion
    {
        word name;
        //- Heterogeneity field value that selects it alone: its region
        //  index for cellZoneRegions, the middle of its range for
        //  namedRegions
        scalar fieldValue = 0;
    };

    //- One ionic model on its points
    struct population
    {
        ionicModel& model;
        //- Domain index of each point; null for the identity
        const labelList* points;
        List<tissueRegion> regions;
        //- Main tissue of every point
        labelList regionOfPoint;
        //- Points in namedRegions blend transitions
        label nBlended = 0;

        population(ionicModel& m, const labelList* p)
        :
            model(m), points(p)
        {}

        label point(const label i) const
        {
            return points ? (*points)[i] : i;
        }
    };


private:

    autoPtr<ionicModel> model_;
    PtrList<population> populations_;

    //- Support-mesh cell of each myocardium cell; null for all cells
    const labelUList* cells_ = nullptr;

    //- Main tissue of every point of a population without heterogeneity
    //  regions
    void oneTissue(population& pop, const label nPoints);

    //- Main tissues from the region heterogeneity field values
    void regionTissues
    (
        population& pop,
        const dictionary& heterogeneityDict,
        const scalarField& fieldValues
    );

    //- Configure the ionicHeterogeneity of modelDict on a population and
    //  derive its main tissues
    void configure
    (
        const fvMesh& mesh,
        const dictionary& modelDict,
        population& pop,
        const label nPoints
    );

    ionicPopulations(const ionicPopulations&) = delete;
    void operator=(const ionicPopulations&) = delete;


public:

    //- One model read from dict on nPoints points of one tissue
    ionicPopulations
    (
        const dictionary& dict,
        const label nPoints,
        const scalar initialDeltaT,
        const Switch solveVmWithinODESolver
    );

    //- The myocardium of ionicProperties (cellModel) on the cells of mesh,
    //  or on all cells without cells
    ionicPopulations
    (
        const fvMesh& mesh,
        const dictionary& cellModel,
        const labelUList* cells,
        const scalar initialDeltaT,
        const Switch solveVmWithinODESolver
    );

    //- The ionic model of the domain, over all populations
    ionicModel& model()
    {
        return model_();
    }

    const ionicModel& model() const
    {
        return model_();
    }

    label size() const
    {
        return populations_.size();
    }

    population& operator[](const label k)
    {
        return populations_[k];
    }

    const population& operator[](const label k) const
    {
        return populations_[k];
    }
};

} // End namespace Foam

#endif

// ************************************************************************* //
