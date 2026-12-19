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
    Foam::NashPanfilov

Description
    Nash-Panfilov (2004) active tension model.

Author
    Simao Nieto de Castro, UCD.

SourceFiles
    NashPanfilov.C
\*---------------------------------------------------------------------------*/

#ifndef NashPanfilov_H
#define NashPanfilov_H

#include "activeTensionModel.H"
#include "ODESystem.H"
#include "cellIntegrator.H"
#include "PtrList.H"
#include "scalarField.H"
#include "dictionary.H"
#include "NashPanfilov_2004Names.H"
#include "overrideTypeName.H"
#include "restartStateIO.H"

namespace Foam
{

class NashPanfilov
:
    public activeTensionModel,
    public cellOdeModel,
    public ODESystem
{
    NashPanfilov(const NashPanfilov&) = delete;
    void operator=(const NashPanfilov&) = delete;

private:

    autoPtr<cellIntegrator> odeSolver_;

    PtrList<scalarField> STATES_;
    PtrList<scalarField> ALGEBRAIC_;
    PtrList<scalarField> RATES_;

    mutable scalarField CONSTANTS_;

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

    virtual CouplingSignal driveSignal() const override
    {
        return CouplingSignal::VM;
    }

    //- Aliev-Panfilov dimensionless time: t* = t_ms / 12.9.
    virtual scalar timeScaleFactor() const override
    {
        return 1000.0/12.9;
    }

    virtual void solveAtPoint
    (
        label i,
        scalar driveVal,
        scalar lambda,
        scalar& Ta
    ) override;

public:

    OverrideTypeName("NashPanfilov");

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
    label cellSize(unsigned) const override { return NUM_STATES; }
    couplingSignalSet requiredSignals(unsigned) const override
    {
        return couplingSignalBit(CouplingSignal::VM);
    }
    couplingSignalSet stateSignals() const override
    {
        return couplingSignalBit(CouplingSignal::ACTIVE_TENSION);
    }
    void initialiseCell(label i, scalar* y, unsigned) const override
    {
        y[::Ta] = STATES_[i][::Ta];
    }
    void publishCell(label, const scalar* y, cellSignals& stage) const override
    {
        stage[CouplingSignal::ACTIVE_TENSION] = y[::Ta];
    }
    void cellRates
    (
        label, scalar, const scalar*, scalar*, const cellOdeInputs&,
        cellSignals&, unsigned, cellGate*
    ) const override;

    NashPanfilov(const dictionary& dict, const label num);

    virtual ~NashPanfilov() = default;

    virtual bool supportsRestartState() const override
    {
        return true;
    }

    virtual bool readRestartState(const fvMesh& mesh) override
    {
        return restartStateIO::readStates
        (
            mesh, type(), NUM_STATES, STATES_
        );
    }

    virtual void writeRestartState(const fvMesh& mesh) const override
    {
        restartStateIO::writeStates
        (
            mesh, type(), NUM_STATES, STATES_
        );
    }

    virtual void refreshRestartState(const fvMesh& mesh) override;

    virtual bool restartTension(scalarField& Ta) const override;

    virtual Requirements requirements() const override
    {
        Requirements r;
        r.needVm = true;
        return r;
    }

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
