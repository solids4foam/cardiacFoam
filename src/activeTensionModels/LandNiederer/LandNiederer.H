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
    Foam::LandNiederer

Description
    Original seven-state Land et al. (2017) active-tension model.

    With calciumRegions 2, for an ionic model with two cytosolic calcium
    regions, each region has its own seven Land states driven by its own
    calcium, and the active tension of the cell is the volume-weighted sum
    of the two. The states and algebraics then carry the suffixes _region1
    and _region2, and AV_Ta is the tension of the cell. Two regions run only
    in a shared cell system with the ionic model.

SourceFiles
    LandNiederer.C

Author
    Simao Nieto de Castro, UCD.
\*---------------------------------------------------------------------------*/

#ifndef LandNiederer_H
#define LandNiederer_H

#include "activeTensionModel.H"
#include "autoPtr.H"
#include "cellIntegrator.H"
#include "ODESystem.H"
#include "overrideTypeName.H"
#include "PtrList.H"
#include "scalarField.H"
#include "scalarMatrices.H"

#include <string>
#include <vector>

#include "LandNiederer_2017Names.H"

namespace Foam
{

class LandNiederer
:
    public activeTensionModel,
    public cellOdeModel,
    public ODESystem
{
    LandNiederer(const LandNiederer&) = delete;
    void operator=(const LandNiederer&) = delete;

    autoPtr<cellIntegrator> odeSolver_;

    PtrList<scalarField> STATES_;
    PtrList<scalarField> ALGEBRAIC_;
    PtrList<scalarField> RATES_;

    mutable scalarField CONSTANTS_;
    scalarField prevLambda_;
    List<scalarField> couplingStates_;
    scalarField couplingPrevLambda_;
    //- Fibre stretch-rate cap [1/s], as in LandNiedererTWorld
    scalar maxLambdaRate_;

    //- Stretch rate (1/ms) of a coupled stage, within the cap
    scalar limitedStretchRate(const cellSignals& stage) const
    {
        const scalar limit = 1e-3*maxLambdaRate_;
        return max(min(stage[CouplingSignal::STRETCH_RATE], limit), -limit);
    }

    mutable scalar currentLambda_;
    mutable scalar currentLambdaRate_;

    //- Number of cytosolic calcium regions, each with its own Land states:
    //  1, or 2 for an ionic model with two calcium regions
    label regions_;

    //- State and algebraic names with a region suffix, for two regions
    std::vector<std::string> nameStore_;
    std::vector<const char*> stateNames_;
    std::vector<const char*> algebraicNames_;

    void updateDerivedConstants();

    void setRegionNames();

    //- Algebraic holding the active tension of the cell
    label tensionIndex() const
    {
        return regions_ > 1 ? regions_*NUM_ALGEBRAIC : label(AV_Ta);
    }

    //- Calcium (mM) and volume fraction of region r from the stage
    scalar regionCalcium(const cellSignals& stage, label r) const;
    scalar regionFraction(const cellSignals& stage, label r) const;

    //- Stop for a path that runs one region only
    void requireOneRegion(const char* path) const;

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
        return regions_*NUM_STATES;
    }

    virtual const char* const* ioAlgebraicNames() const override;

    virtual label ioNumAlgebraic() const override
    {
        return regions_*NUM_ALGEBRAIC + (regions_ > 1 ? 1 : 0);
    }

    virtual CouplingSignal driveSignal() const override
    {
        return CouplingSignal::CAI;
    }

    //- Land et al. (2017) is formulated in ms.
    virtual scalar timeScaleFactor() const override
    {
        return 1000.0;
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

    OverrideTypeName("LandNiederer");

    scalar previousStretch(label i) const override { return prevLambda_[i]; }
    const cellOdeModel* cellOde() const override { return this; }
    cellStateView cellStorage(unsigned) override
    {
        cellStateView view;
        view.rows = &STATES_;
        view.width = regions_*NUM_STATES;
        view.points = STATES_.size();
        return view;
    }
    label cellSize(unsigned) const override { return regions_*NUM_STATES; }
    couplingSignalSet requiredSignals(unsigned) const override
    {
        return couplingSignalBit(CouplingSignal::STRETCH)
             | couplingSignalBit(CouplingSignal::STRETCH_RATE)
             | (
                   regions_ > 1
                 ? calciumRegionSignals
                 : couplingSignalBit(CouplingSignal::CAI)
               );
    }
    couplingSignalSet rateSignals() const override
    {
        return couplingSignalBit(CouplingSignal::ACTIVE_TENSION)
             | (
                   regions_ > 1
                 ? couplingSignalBit
                   (CouplingSignal::TROPONIN_BINDING_RATE_REGION_1)
                 | couplingSignalBit
                   (CouplingSignal::TROPONIN_BINDING_RATE_REGION_2)
                 : couplingSignalBit(CouplingSignal::TROPONIN_BINDING_RATE)
               );
    }
    void initialiseCell(label i, scalar* y, unsigned) const override
    {
        forAll(STATES_[i], j) y[j] = STATES_[i][j];
    }
    void cellRates
    (
        label, scalar, const scalar*, scalar*, const cellOdeInputs&,
        cellSignals&, unsigned, cellGate*
    ) const override;
    void acceptReaction
    (
        label, scalar, const cellOdeInputs&, const cellSignals&
    ) override;

    LandNiederer(const dictionary& dict, const label nIntegrationPoints);

    virtual ~LandNiederer() = default;

    virtual bool supportsCouplingIterations() const override { return true; }
    virtual void checkpointCouplingState() override;
    virtual void restoreCouplingState() override;

    virtual bool supportsRestartState() const override
    {
        return true;
    }

    virtual bool readRestartState(const fvMesh& mesh) override;

    virtual void writeRestartState(const fvMesh& mesh) const override;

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
