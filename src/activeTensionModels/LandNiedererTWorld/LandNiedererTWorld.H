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
    Foam::LandNiedererTWorld

Description
    Six-state Land-style contraction subsystem of T-World as an active tension
    model driven by [Ca2+]_i and fibre stretch.

Author
    Simao Nieto de Castro, UCD.

SourceFiles
    LandNiedererTWorld.C
\*---------------------------------------------------------------------------*/

#ifndef LandNiedererTWorld_H
#define LandNiedererTWorld_H

#include "activeTensionModel.H"
#include "cellOdeModel.H"
#include "landStretchRate.H"
#include "overrideTypeName.H"

#include "ODESystem.H"
#include "cellIntegrator.H"
#include "autoPtr.H"
#include "PtrList.H"
#include "scalarField.H"
#include "scalarMatrices.H"

#include "LandNiedererTWorld_2025Names.H"

namespace Foam
{

class LandNiedererTWorld
:
    public activeTensionModel,
    public cellOdeModel,
    public ODESystem
{
    // Private data

        //- ODE solver
        autoPtr<cellIntegrator> odeSolver_;
        cellIntegrator& standaloneSolver();

        //- Per-integration-point ODE state storage
        PtrList<scalarField> STATES_;

        //- Per-integration-point algebraic variable storage
        PtrList<scalarField> ALGEBRAIC_;

        //- Per-integration-point ODE rate storage
        PtrList<scalarField> RATES_;

        //- Shared (broadcast) constant storage
        mutable scalarField CONSTANTS_;

        //- Fibre stretch-rate cap [1/s]
        scalar maxLambdaRate_;

        //- Lambda at current integration point (for derivatives() sub-steps)
        mutable scalar currentLambda_;

        //- lambda_rate at current integration point (for derivatives() sub-steps)
        mutable scalar currentLambdaRate_;


protected:

    // I/O metadata hooks (override base class nullptr defaults)

        virtual const PtrList<scalarField>* ioStatesPtr() const override
        {
            return &STATES_;
        }

        virtual const PtrList<scalarField>* ioAlgebraicPtr() const override
        {
            return &ALGEBRAIC_;
        }

        virtual const PtrList<scalarField>* ioRatesPtr() const override
        {
            return &RATES_;
        }

        virtual const scalarField* ioConstantsPtr() const override
        {
            return &CONSTANTS_;
        }

        virtual label ioNumConstants() const override
        {
            return NUM_CONSTANTS;
        }

        virtual const char* const* ioConstantNames() const override;

        virtual const char* const* ioStateNames() const override;

        virtual label ioNumStates() const override
        {
            return NUM_STATES;
        }

        virtual const char* const* ioAlgebraicNames() const override;

        virtual label ioNumAlgebraic() const override
        {
            return NUM_ALGEBRAIC;
        }

        virtual bool supportsRestartState() const override
        {
            return true;
        }

        virtual bool readRestartState(const fvMesh& mesh) override;

        virtual void writeRestartState(const fvMesh& mesh) const override;

        virtual void refreshRestartState
        (
            const fvMesh& mesh,
            const scalarField& lambda
        ) override;

        virtual bool restartTension(scalarField& Ta) const override;

        virtual bool storesStretch() const override
        {
            return true;
        }

        //- This model is driven by intracellular calcium.
        virtual CouplingSignal driveSignal() const override
        {
            return CouplingSignal::CAI;
        }

        //- TWorld's tension subsystem is formulated in ms.
        virtual scalar timeScaleFactor() const override
        {
            return 1000.0;
        }

        //- Advance the ODE of point i over one step and write Ta [kPa]; driveVal
        //  is [Ca2+]_i in mM, lambda the sarcomere stretch ratio
        virtual void solveAtPoint
        (
            label i,
            scalar driveVal,
            scalar lambda,
            scalar& Ta
        ) override;


public:
    void acceptReaction
    (
        label, scalar, const cellOdeInputs&, const cellSignals&
    ) override;
    cellStateView cellStorage(unsigned) override
    {
        cellStateView view;
        view.width = NUM_STATES;
        view.rows = &STATES_;
        view.points = STATES_.size();
        return view;
    }
    const cellOdeModel* cellOde() const override { return this; }

    label troponinStateIndex() const override { return Ca_TRPN; }
    label cellSize(unsigned) const override { return NUM_STATES; }
    couplingSignalSet requiredSignals(unsigned) const override
    {
        return couplingSignalBit(CouplingSignal::CAI)
             | couplingSignalBit(CouplingSignal::STRETCH)
             | couplingSignalBit(CouplingSignal::STRETCH_RATE);
    }
    couplingSignalSet rateSignals() const override
    {
        return tensionRateSignals();
    }
    void cellRates
    (
        label, scalar, const scalar*, scalar*, const cellOdeInputs&,
        cellSignals&, unsigned
    ) const override;

    OverrideTypeName("LandNiedererTWorld");

    // Constructors

        LandNiedererTWorld
        (
            const dictionary& dict,
            const label nIntegrationPoints
        );

    // Destructor

        virtual ~LandNiedererTWorld() = default;


    // Member Functions

        //- Declare that this model needs [Ca2+]_i from the provider
        virtual Requirements requirements() const override;

        //- Number of ODEs (= NUM_STATES = 6)
        virtual label nEqns() const override;

        //- ODE RHS — called by the ODE solver during sub-stepping.
        //  Reads currentDriveSignal_ (Cai), currentLambda_, currentLambdaRate_.
        virtual void derivatives
        (
            const scalar t,
            const scalarField& y,
            scalarField& dydt
        ) const override;

        //- Jacobian not implemented; use explicit ODE solvers (e.g. RK45).
        virtual void jacobian
        (
            const scalar t,
            const scalarField& y,
            scalarField& dfdx,
            scalarSquareMatrix& dfdy
        ) const override;
};

} // End namespace Foam

#endif

// ************************************************************************* //
