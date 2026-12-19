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
    Foam::LandNiedererBatched

Description
    Batched original seven-state Land et al. (2017) active-tension model.

Author
    Simao Nieto de Castro, UCD.
\*---------------------------------------------------------------------------*/

#ifndef LandNiedererBatched_H
#define LandNiedererBatched_H

#include "batchedActiveTensionModel.H"
#include "overrideTypeName.H"

#include "../LandNiederer/LandNiederer_2017Names.H"

namespace Foam
{

class LandNiedererBatched
:
    public batchedActiveTensionModel
{
    LandNiedererBatched(const LandNiedererBatched&) = delete;
    void operator=(const LandNiedererBatched&) = delete;

    mutable scalarField CONSTANTS_;
    mutable scalarField prevLambda_;
    mutable scalarField lambdaRate_;
    //- Fibre stretch-rate cap [1/s], as in LandNiedererTWorld
    scalar maxLambdaRate_;

    //- Stretch rate (1/ms) of a coupled stage, within the cap
    scalar limitedStretchRate(const cellSignals& stage) const
    {
        const scalar limit = 1e-3*maxLambdaRate_;
        return max(min(stage[CouplingSignal::STRETCH_RATE], limit), -limit);
    }
    mutable scalarField restartTa_;
    scalarField couplingPrevLambda_;

    void updateDerivedConstants();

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

    virtual scalar driveSignalScaleFactor() const override
    {
        return 1000.0;
    }

    virtual void evaluateHotPathStateForCell
    (
        label cellI,
        scalar modelTime,
        scalar driveSignal,
        scalar lambda,
        const scalarUList& stateValues,
        scalarUList& rateValues,
        scalarUList& algebraicValues
    ) const override;

    virtual scalar activeTensionFromHotPath
    (
        label cellI,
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
    void beginSharedDeviceInputs(const cellDeviceBatch&) const override;
#endif

public:

    OverrideTypeName("LandNiedererBatched");

    scalar previousStretch(label i) const override { return prevLambda_[i]; }
    void evaluateReaction
    (
        label, scalar, const cellOdeInputs&, const cellSignals&,
        const scalarUList&, scalarUList&, scalarUList&
    ) const override;
    void acceptReaction
    (
        label, scalar, const cellOdeInputs&, const cellSignals&
    ) override;

    LandNiedererBatched(const dictionary& dict, const label num);

    virtual ~LandNiedererBatched() = default;

    virtual bool supportsCouplingIterations() const override { return true; }
    virtual void checkpointCouplingState() override;
    virtual void restoreCouplingState() override;

    virtual Requirements requirements() const override
    {
        Requirements requirements;
        requirements.needCai = true;
        requirements.needsLambda = true;
        return requirements;
    }

    virtual scalar timeScaleFactor() const override
    {
        return 1000.0;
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

// ************************************************************************* //
