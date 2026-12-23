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
    Foam::RDQ20MFBatched

Description
    Batched mean-field RDQ20 active-tension model of Regazzoni et al.
    (2020), 20 states, on the host and on a CUDA device.
    Port of models_cpp/model_RDQ20_MF.cpp of the authors' code,
    https://github.com/FrancescoRegazzoni/cardiac-activation
    (MIT License, Copyright (c) 2020 Francesco Regazzoni; text in README.md
    of RDQ20MF).

SourceFiles
    RDQ20MFBatched.C

Author
    Simao Nieto de Castro, UCD.
\*---------------------------------------------------------------------------*/

#ifndef RDQ20MFBatched_H
#define RDQ20MFBatched_H

#include "batchedActiveTensionModel.H"
#include "landStretchRate.H"
#include "overrideTypeName.H"

#include "../RDQ20MF/RDQ20MF_2020Names.H"

namespace Foam
{

class RDQ20MFBatched
:
    public batchedActiveTensionModel
{
    RDQ20MFBatched(const RDQ20MFBatched&) = delete;
    void operator=(const RDQ20MFBatched&) = delete;

    mutable scalarField CONSTANTS_;
    mutable scalarField lambdaRate_;
    //- Fibre stretch-rate cap [1/s], as in the Land models
    scalar maxLambdaRate_;

    //- Evaluate the model at cell i; stretch rate in 1/s
    void evaluate
    (
        label i, const scalar* y, scalar* rates, scalar* algebraic,
        scalar Cai, scalar lambda, scalar lambdaRate
    ) const;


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

    virtual bool storesStretch() const override
    {
        return true;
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
    virtual void launchMountedRates(mountedTensionArgs args) const override;

    virtual void downloadCUDATension(scalarField& Ta) const override;
#endif

    label troponinRateAlgebraicIndex() const override
    {
        return AV_boundTroponin_rate;
    }

public:

    OverrideTypeName("RDQ20MFBatched");

    void evaluateReaction
    (
        label, scalar, const cellOdeInputs&, const cellSignals&,
        const scalarUList&, scalarUList&, scalarUList&
    ) const override;
    void acceptReaction
    (
        label, scalar, const cellOdeInputs&, const cellSignals&
    ) override;

    RDQ20MFBatched(const dictionary& dict, const label num);

    virtual ~RDQ20MFBatched() = default;

    virtual Requirements requirements() const override
    {
        Requirements requirements;
        requirements.needCai = true;
        requirements.needsLambda = true;
        return requirements;
    }

    //- The published equations are in s.
    virtual scalar timeScaleFactor() const override
    {
        return 1.0;
    }

    virtual void calculateTension
    (
        const scalar t,
        const scalar dt,
        const scalarField& lambda,
        scalarField& Ta
    ) override;

};

} // End namespace Foam

#endif

// ************************************************************************* //
