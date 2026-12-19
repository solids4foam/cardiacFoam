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
    Foam::LandNiedererTWorldBatched

Description
    TWorld's six-state Land-style tension subsystem implemented for batched
    CPU/GPU execution.

Author
    Simao Nieto de Castro, UCD.
\*---------------------------------------------------------------------------*/

#ifndef LandNiedererTWorldBatched_H
#define LandNiedererTWorldBatched_H

#include "LandTWorldCell.H"
#include "batchedActiveTensionModel.H"
#include "../LandNiedererTWorld/LandNiedererTWorld_2025Names.H"
#include "overrideTypeName.H"

namespace Foam
{

class LandNiedererTWorldBatched
:
    public LandTWorldCell,
    public batchedActiveTensionModel
{
    scalar tensionInitial(label i, label j) const override { return state(i, j); }
    scalarField& tensionConstants() const override { return CONSTANTS_; }
    scalar stretchRateLimit() const override { return 1e-3*maxLambdaRate_; }

    LandNiedererTWorldBatched(const LandNiedererTWorldBatched&) = delete;
    void operator=(const LandNiedererTWorldBatched&) = delete;

    mutable scalarField CONSTANTS_;
    mutable scalarField prevLambda_;
    mutable scalarField lambdaRate_;

    //- Cap of the stretch rate passed to the model
    scalar maxLambdaRate_;
    mutable scalarField restartTa_;

protected:

    virtual const char* const* ioConstantNames() const override;
    virtual const char* const* ioStateNames() const override;
    virtual const char* const* ioAlgebraicNames() const override;

    virtual const scalarField* ioConstantsPtr() const override
    {
        return &CONSTANTS_;
    }

    virtual label ioNumConstants() const override
    {
        return NUM_CONSTANTS;
    }

    virtual CouplingSignal driveSignal() const override
    {
        return CouplingSignal::CAI;
    }

    virtual void evaluateHotPathStateForCell
    (
        const label cellI,
        const scalar modelTime,
        const scalar driveSignal,
        const scalar lambda,
        const scalarUList& stateValues,
        scalarUList& rateValues,
        scalarUList& algebraicValues
    ) const override;

    virtual scalar activeTensionFromHotPath
    (
        const label cellI,
        const scalarUList& stateValues,
        const scalarUList& algebraicValues
    ) const override
    {
        return algebraicValues[AV_Ta];
    }

#ifdef HAS_CUDA
    virtual void prepareCUDAInputs
    (
        const scalarField& driveSignals,
        const scalarField& lambda
    ) const override;

    virtual void uploadCUDAInputs() const override;

    virtual void launchCUDAKernel() const override;

    virtual void downloadCUDATension(scalarField& Ta) const override;

    bool hasSharedDevice() const override { return true; }
    void sharedDeviceInputs(const cellDeviceBatch&) const override;
    void sharedDeviceOutputs(const cellDeviceBatch&) const override;
#endif

public:
    void batchRates(const cellBatch&) const override;
    scalar previousStretch(label i) const override { return prevLambda_[i]; }
    void acceptReaction
    (
        label, scalar, const cellOdeInputs&, const cellSignals&
    ) override;
    const cellOdeModel* cellOde() const override { return this; }
    void beginDevice(const cellDeviceBatch& b) const override
    {
        beginSharedDevice(b);
    }
    void ratesDevice(const cellDeviceBatch& b) const override
    {
        ratesSharedDevice(b);
    }
    void advanceDevice(const cellDeviceBatch& b, scalar dt, bool) const override
    {
        advanceSharedDevice(b, dt);
    }
    void endDevice(const cellDeviceBatch& b) const override
    {
        endSharedDevice(b);
    }

    OverrideTypeName("LandNiedererTWorldBatched");

    LandNiedererTWorldBatched(const dictionary& dict, const label num);

    virtual ~LandNiedererTWorldBatched() = default;

    virtual Requirements requirements() const override
    {
        Requirements r;
        r.needCai = true;
        r.needVm = false;
        r.needsLambda = true;
        return r;
    }

    virtual scalar timeScaleFactor() const override
    {
        return 1000.0; // scales dt from s to ms for the batched executor
    }

    virtual void calculateTension
    (
        const scalar t,
        const scalar dt,
        const scalarField& lambda,
        scalarField& Ta
    ) override;

    virtual bool readRestartState(const fvMesh& mesh) override;

    virtual void writeRestartState(const fvMesh& mesh) const override;

    virtual void refreshRestartState(const fvMesh& mesh) override;

    virtual bool restartTension(scalarField& Ta) const override;
};

} // End namespace Foam

#endif
