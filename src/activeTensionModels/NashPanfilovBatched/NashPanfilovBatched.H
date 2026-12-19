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
    Foam::NashPanfilovBatched

Description
    Nash-Panfilov (2004) active tension model implemented for batched GPU
    execution.

Author
    Simao Nieto de Castro, UCD.
\*---------------------------------------------------------------------------*/

#ifndef NashPanfilovBatched_H
#define NashPanfilovBatched_H

#include "batchedActiveTensionModel.H"
#include "../NashPanfilov/NashPanfilov_2004Names.H"
#include "overrideTypeName.H"

namespace Foam
{

class NashPanfilovBatched
:
    public batchedActiveTensionModel
{
    NashPanfilovBatched(const NashPanfilovBatched&) = delete;
    void operator=(const NashPanfilovBatched&) = delete;

    mutable scalarField CONSTANTS_;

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
        return CouplingSignal::VM;
    }

    virtual scalar timeScaleFactor() const override
    {
        return 1000.0 / 12.9;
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
        return stateValues[::Ta];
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

    OverrideTypeName("NashPanfilovBatched");

    NashPanfilovBatched(const dictionary& dict, const label num);

    virtual ~NashPanfilovBatched() = default;

    virtual Requirements requirements() const override
    {
        Requirements r;
        r.needVm = true;
        return r;
    }
};

} // End namespace Foam

#endif
