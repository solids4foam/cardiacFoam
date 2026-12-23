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
    Foam::RDQ20MF

Description
    Mean-field RDQ20 active-tension model of Regazzoni et al. (2020),
    20 states.
    Port of models_cpp/model_RDQ20_MF.cpp of the authors' code,
    https://github.com/FrancescoRegazzoni/cardiac-activation
    (MIT License, Copyright (c) 2020 Francesco Regazzoni; text in README.md).

SourceFiles
    RDQ20MF.C

Author
    Simao Nieto de Castro, UCD.
\*---------------------------------------------------------------------------*/

#ifndef RDQ20MF_H
#define RDQ20MF_H

#include "activeTensionModel.H"
#include "landStretchRate.H"
#include "autoPtr.H"
#include "cellIntegrator.H"
#include "ODESystem.H"
#include "overrideTypeName.H"
#include "PtrList.H"
#include "scalarField.H"
#include "scalarMatrices.H"

#include "RDQ20MF_2020Names.H"

namespace Foam
{

class RDQ20MF
:
    public activeTensionModel,
    public cellOdeModel,
    public ODESystem
{
    RDQ20MF(const RDQ20MF&) = delete;
    void operator=(const RDQ20MF&) = delete;

    autoPtr<cellIntegrator> odeSolver_;

    PtrList<scalarField> STATES_;
    PtrList<scalarField> ALGEBRAIC_;
    PtrList<scalarField> RATES_;

    scalarField CONSTANTS_;
    //- Fibre stretch-rate cap [1/s], as in the Land models
    scalar maxLambdaRate_;

    //- Evaluate the model at integration point i; stretch rate in 1/s
    void evaluate
    (
        label i, const scalar* y, scalar* rates, scalar* algebraic,
        scalar Cai, scalar lambda, scalar lambdaRate
    ) const;

    label currentPoint_;
    scalar currentLambda_;
    scalar currentLambdaRate_;

protected:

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

    virtual bool storesStretch() const override
    {
        return true;
    }

    virtual CouplingSignal driveSignal() const override
    {
        return CouplingSignal::CAI;
    }

    //- The published equations are in s.
    virtual scalar timeScaleFactor() const override
    {
        return 1.0;
    }

    virtual scalar driveSignalScaleFactor() const override
    {
        return 1000.0;
    }

    virtual void solveAtPoint
    (
        label i,
        scalar driveVal,
        scalar lambda,
        scalar& Ta
    ) override;

public:

    OverrideTypeName("RDQ20MF");

    const cellOdeModel* cellOde() const override { return this; }
    cellStateView cellStorage(unsigned) override
    {
        cellStateView view;
        view.rows = &STATES_;
        view.width = NUM_STATES;
        view.points = STATES_.size();
        return view;
    }
    label cellSize(unsigned) const override { return NUM_STATES; }
    couplingSignalSet requiredSignals(unsigned) const override
    {
        return couplingSignalBit(CouplingSignal::CAI)
             | couplingSignalBit(CouplingSignal::STRETCH)
             | couplingSignalBit(CouplingSignal::STRETCH_RATE);
    }
    couplingSignalSet rateSignals() const override
    {
        return couplingSignalBit(CouplingSignal::ACTIVE_TENSION)
             | couplingSignalBit(CouplingSignal::TROPONIN_BINDING_RATE);
    }
    void cellRates
    (
        label, scalar, const scalar*, scalar*, const cellOdeInputs&,
        cellSignals&, unsigned
    ) const override;
    void acceptReaction
    (
        label, scalar, const cellOdeInputs&, const cellSignals&
    ) override;

    RDQ20MF(const dictionary& dict, const label nIntegrationPoints);

    //- Stop when the calcium dissociation constant is not positive at
    //  fibre stretch lambda of integration point i
    static void checkDissociation
    (
        const scalarField& constants,
        scalar lambda,
        label i
    );

    //- Stop when Ca_i, in unit, of integration point i is negative
    static void checkCalcium(scalar Cai, const word& unit, label i);

    virtual ~RDQ20MF() = default;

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

    virtual Requirements requirements() const override;

    virtual label nEqns() const override
    {
        return NUM_STATES;
    }

    virtual void derivatives
    (
        const scalar t,
        const scalarField& y,
        scalarField& dydt
    ) const override;

    virtual void jacobian
    (
        const scalar t,
        const scalarField& y,
        scalarField& dfdt,
        scalarSquareMatrix& dfdy
    ) const override;
};

} // End namespace Foam

#endif

// ************************************************************************* //
