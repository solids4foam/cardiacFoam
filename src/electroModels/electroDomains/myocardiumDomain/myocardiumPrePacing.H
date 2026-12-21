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

#include "fvMesh.H"
#include "volFields.H"
#include "ionicPopulations.H"
#include "prePacingIO.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

class activeTensionModel;

/*---------------------------------------------------------------------------*\
                     Class myocardiumPrePacing Declaration
\*---------------------------------------------------------------------------*/

class myocardiumPrePacing
{
    // Private Data

        //- Pacing of one main tissue of a population
        struct tissueRegion
        {
            //- prePacingProperties settings, read once (a collective read
            //  in parallel)
            prePacingIO::PrePacingConfig config;

            //- Index over the regions of all populations
            label unit = 0;

            bool paced = false;

            //- Converged ionic state of its single cell
            scalarField ionicState;
        };

        //- One ionic population and the pacing of its main tissues
        struct population
        {
            const ionicPopulations::population& cells;

            List<tissueRegion> regions;

            //- ionicHeterogeneity with transitions disabled, for single cells
            bool hasHeterogeneity = false;
            dictionary pureHeterogeneityDict;

            explicit population(const ionicPopulations::population& c)
            :
                cells(c)
            {}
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

        //- Pacing settings of the main tissues of a population
        void setRegions(population& pop);

        //- Single-cell time step of a main tissue [s]
        scalar singleCellDt(const tissueRegion& region) const;

        //- Processor that paces a main tissue
        static label owner(const tissueRegion& region)
        {
            return region.unit % Pstream::nProcs();
        }

        //- The single cell of main tissue regionI of a population
        autoPtr<ionicPopulations> newSingleCell
        (
            const population& pop,
            const label regionI
        ) const;

        void seedIonic(const population& pop) const;

        myocardiumPrePacing(const myocardiumPrePacing&) = delete;
        void operator=(const myocardiumPrePacing&) = delete;


public:

    // Constructors

        //- Construct from the myocardium mesh and its ionic populations,
        //  with one point per mesh cell. VmPtr is the myocardium Vm field,
        //  or null.
        myocardiumPrePacing
        (
            const fvMesh& mesh,
            const scalar dt,
            const ionicPopulations& populations,
            volScalarField* VmPtr
        );


    // Selectors

        //- The pre-pacing of populations on myocardiumMesh when
        //  constant/prePacingProperties of mesh enables it, else null
        static autoPtr<myocardiumPrePacing> New
        (
            const fvMesh& mesh,
            const fvMesh& myocardiumMesh,
            const scalar dt,
            const ionicPopulations& populations,
            volScalarField* VmPtr
        );


    // Member Functions

        void pace(activeTensionModel* tension, const dictionary& options);
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
