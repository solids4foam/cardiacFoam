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
    Foam::myocardiumPrePacing

Description
    Single-cell pre-pacing of the myocardium's main tissues, driven by
    constant/prePacingProperties. The ionic populations are those the cell
    reaction mounts: the ionic model, or each ionicModels block. Within a
    population, a main tissue is its 'tissue' entry, or each of its
    ionicHeterogeneity regions with its own constants and overrides.
    Blend-transition and gradientAxes-scaled cells keep their own constants
    and start from their dominant region's state.

    Pace each enabled region once, including active tension when selected.
    Seed all participating states from the same accepted beat, and the
    myocardium Vm field when the domain has one.

SourceFiles
    myocardiumPrePacing.C
\*---------------------------------------------------------------------------*/

#ifndef myocardiumPrePacing_H
#define myocardiumPrePacing_H

#include "regIOobject.H"
#include "fvMesh.H"
#include "volFields.H"
#include "ionicModel.H"
#include "prePacingIO.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

class activeTensionModel;

/*---------------------------------------------------------------------------*\
                     Class myocardiumPrePacing Declaration
\*---------------------------------------------------------------------------*/

class myocardiumPrePacing
:
    public regIOobject
{
    // Private Data

        //- One main tissue of a population
        struct tissueRegion
        {
            word name;

            //- Heterogeneity field value of its single cell
            scalar fieldValue = 0;

            //- prePacingProperties settings, read once (a collective read
            //  in parallel)
            prePacingIO::PrePacingConfig config;

            //- Index over the regions of all populations
            label unit = 0;

            bool paced = false;

            //- Converged ionic state of its single cell
            scalarField ionicState;
        };

        //- One ionic population, with its own model and dictionary
        struct population
        {
            ionicModel& model;

            //- Myocardium index of each population point; null for the
            //  identity
            const labelList* points;

            List<tissueRegion> regions;

            //- Main tissue of every population point
            labelList cellRegion;

            //- Points in namedRegions blend transitions
            label nBlendedCells = 0;

            //- ionicHeterogeneity with transitions disabled, for single cells
            bool hasHeterogeneity = false;
            dictionary pureHeterogeneityDict;

            population(ionicModel& m, const labelList* p)
            :
                model(m), points(p)
            {}

            label point(const label i) const
            {
                return points ? (*points)[i] : i;
            }
        };

        const fvMesh& mesh_;
        //- Myocardium Vm, seeded too; null without a Vm field
        volScalarField* VmPtr_;

        //- Case time step, the single-cell default [s]
        const scalar dt_;

        PtrList<population> populations_;

        //- Number of main tissues over all populations
        label nUnits_;


    // Private Member Functions

        //- Main tissues and the tissue of every point of a population.
        //  fieldValues holds, per population point, the ionicHeterogeneity
        //  field (region index for cellZoneRegions, t for namedRegions);
        //  empty without ionicHeterogeneity.
        void setRegions(population& pop, const scalarField& fieldValues);

        //- Single-cell time step of a main tissue [s]
        scalar singleCellDt(const tissueRegion& region) const;

        //- Processor that paces a main tissue
        static label owner(const tissueRegion& region)
        {
            return region.unit % Pstream::nProcs();
        }

        autoPtr<ionicModel> newSingleCell
        (
            const population& pop,
            const tissueRegion& region
        ) const;

        void seedIonic(const population& pop) const;


public:

    TypeName("myocardiumPrePacing");


    // Constructors

        //- Construct from the myocardium mesh and its ionic model, with one
        //  point per mesh cell. heterogeneityFieldValues holds the field
        //  values of each ionic population, in the order the model visits
        //  them (see setRegions). VmPtr is the myocardium Vm field, or null.
        myocardiumPrePacing
        (
            const fvMesh& mesh,
            const scalar dt,
            ionicModel& tissue,
            const List<scalarField>& heterogeneityFieldValues,
            volScalarField* VmPtr
        );


    // Member Functions

        void pace(activeTensionModel* tension, const dictionary& options);

        virtual bool writeData(Ostream&) const
        {
            return true;
        }
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
