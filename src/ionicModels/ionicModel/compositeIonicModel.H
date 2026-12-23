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
    Foam::compositeIonicModel

Description
    An ionic model made of one member ionic model per block, each member
    integrating its own subset of the integration points. Vm and the Vm rate
    are gathered into each member, and Iion is scattered back.

SourceFiles
    compositeIonicModel.C
\*---------------------------------------------------------------------------*/

#ifndef compositeIonicModel_H
#define compositeIonicModel_H

#include "ionicModel.H"
#include "overrideTypeName.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                     Class compositeIonicModel Declaration
\*---------------------------------------------------------------------------*/

class compositeIonicModel
:
    public ionicModel
{
    // Private Data

        //- Block names, in member order
        wordList blockNames_;

        //- One member ionic model per block
        PtrList<ionicModel> models_;

        //- Integration points of each block
        List<labelList> points_;

        //- Block of each integration point
        labelList blockOf_;

        //- Index of each integration point within its block
        labelList localOf_;

        //- Per-block gather and scatter buffers
        mutable PtrList<scalarField> VmBuf_;
        mutable PtrList<scalarField> ImBuf_;
        PtrList<scalarField> rateBuf_;

        //- Per-block export buffers, block point j at index j
        List<PtrList<volScalarField>> exportBuf_;


    // Private Member Functions

        //- Copy the block-k values of a full field into part
        void gather
        (
            const scalarField& full,
            const label k,
            scalarField& part
        ) const;

        //- Copy part into the block-k values of a full field
        void scatter
        (
            const scalarField& part,
            const label k,
            scalarField& full
        ) const;

        //- Fatal if block k's cell list differs from its integration points
        void checkBlockCells(const fvMesh& mesh, const label k) const;

        //- No copy construct
        compositeIonicModel(const compositeIonicModel&) = delete;

        //- No copy assignment
        void operator=(const compositeIonicModel&) = delete;


public:

    //- Runtime type information
    OverrideTypeName("compositeIonicModel");


    // Constructors

        //- Construct a member per block; blockOfPoint is each point's block
        compositeIonicModel
        (
            const dictionary& dict,
            const wordList& blockNames,
            const UPtrList<const dictionary>& memberDicts,
            const labelList& blockOfPoint,
            const scalar initialDeltaT,
            const Switch solveVmWithinODESolver = false
        );


    //- Destructor
    virtual ~compositeIonicModel() = default;


    // Member Functions

        void visitPopulations(const populationVisitor& visit) override
        {
            forAll(models_, k) visit(models_[k], &points_[k]);
        }

        bool supportsCellExecution(bool batch) const override
        {
            for (const auto& model : models_)
            {
                if (!model.supportsCellExecution(batch)) return false;
            }
            return true;
        }

        // Block selection

            //- Names of the sub-dictionaries of an ionicModels dictionary
            static wordList blockNames(const dictionary& blocksDict);

            //- Settings shared by the blocks, with the entries of block name
            //  over them and without its cell selection
            static dictionary blockDictionary
            (
                const dictionary& shared,
                const dictionary& blocksDict,
                const word& name
            );

            //- Block of every mesh cell from each block's cellZone or field range, -1 for none
            static labelList cellBlocks
            (
                const fvMesh& mesh,
                const dictionary& blocksDict,
                const wordList& blockNames
            );

            //- Fatal if a cell of the myocardium belongs to no block
            static void checkAllAssigned
            (
                const labelUList& blockOfCell,
                const dictionary& blocksDict
            );


        // Blocks

            label nBlocks() const
            {
                return models_.size();
            }

            const word& blockName(const label k) const
            {
                return blockNames_[k];
            }

            ionicModel& member(const label k)
            {
                return models_[k];
            }

            const ionicModel& member(const label k) const
            {
                return models_[k];
            }

            //- Integration points of block k
            const labelList& points(const label k) const
            {
                return points_[k];
            }


        // ODE system, never integrated as a whole

            virtual label nEqns() const override
            {
                return 0;
            }

            virtual void derivatives
            (
                const scalar,
                const scalarField&,
                scalarField&
            ) const override
            {
                NotImplemented;
            }


        // Integration

            virtual void solveODE
            (
                const scalar stepStartTime,
                const scalar deltaT,
                const scalarField& Vm,
                scalarField& Im
            ) override;

            virtual bool supportsVmRateCoupling() const override;

            virtual bool supportsIonicCurrentEvaluation() const override;

            virtual void evaluateIonicCurrent
            (
                const scalar t,
                const scalarField& Vm,
                scalarField& Im
            ) override;

            virtual bool hasActiveStimulus() const override;


        // Coupling signals

            virtual bool hasSignal(CouplingSignal s) const override;

            virtual scalar signal(label i, CouplingSignal s) const override;


        // Restart

            virtual bool supportsRestartState() const override;

            virtual bool readRestartState(const fvMesh& mesh) override;

            virtual void writeRestartState(const fvMesh& mesh) const override;

            virtual void refreshRestartState
            (
                const scalar t,
                const scalarField& Vm
            ) override;

            virtual bool VmFromState(scalarField& Vm) const override;


        // Output

            //- Union of the members' exported names
            virtual wordList exportedFieldNames() const override;

            //- Each point from its own member; zero where it lacks the name
            virtual void exportStates
            (
                PtrList<volScalarField>& outFields
            ) override;

            virtual void exportFields
            (
                const wordList& fieldNames,
                PtrList<volScalarField>& outFields
            ) const override;


        // Heterogeneity is configured on each member

            virtual void configureIonicHeterogeneity
            (
                const scalarField&,
                const dictionary&
            ) override;

            virtual void configureGradientAxisHeterogeneity
            (
                const scalarField&,
                const dictionary&
            ) override;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
