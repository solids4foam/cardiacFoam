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
    Foam::PerisYagueBatched

Description
    Batched GPU-oriented wrapper for the Peris-Yague 2022 ionic model.

Author
    Simao Nieto de Castro, UCD.

SourceFiles
    PerisYagueBatched.C
\*---------------------------------------------------------------------------*/

#ifndef PerisYagueBatched_H
#define PerisYagueBatched_H

#include "configuredBatchedIonicModel.H"
#include "PerisYague_2022Names.H"
#include "PerisYague_2022Batch.H"
#include "StimulusProtocolPOD.H"
#include "overrideTypeName.H"
#include "volFields.H"

#ifdef HAS_CUDA
#include "batchedIonicCoreCUDA.H"
#endif

namespace Foam
{

class PerisYagueBatched
:
    public configuredBatchedIonicModel
{
    template<class Model>
    friend class BatchedKernelModelHooksView;

    PerisYagueBatched(const PerisYagueBatched&) = delete;
    void operator=(const PerisYagueBatched&) = delete;

protected:

    mutable StimulusProtocolPOD stimulusPOD_;

    virtual scalar ionicCurrentFromEvaluation
    (
        const scalarUList& algebraicValues
    ) const override final
    {
        return algebraicValues[Iion_cm];
    }

    virtual scalar ionicCurrentFromHotPathSupport
    (
        const scalarUList& supportValues
    ) const override final;

    virtual bool usesCompactSupport() const override final
    {
        return true;
    }

    virtual void evaluateState
    (
        const scalar modelTime,
        const scalarUList& stateValues,
        scalarUList& rateValues,
        scalarUList& algebraicValues
    ) const override final;

    virtual void evaluateState
    (
        const label cellI,
        const scalar modelTime,
        const scalarUList& stateValues,
        scalarUList& rateValues,
        scalarUList& algebraicValues
    ) const override final;

    virtual void evaluateHotPathState
    (
        const scalar modelTime,
        const scalarUList& stateValues,
        scalarUList& rateValues,
        scalarUList& supportValues
    ) const override final;

    virtual void evaluateHotPathState
    (
        const label cellI,
        const scalar modelTime,
        const scalarUList& stateValues,
        scalarUList& rateValues,
        scalarUList& supportValues
    ) const override final;

    virtual bool rushLarsenParametersFromHotPathSupport
    (
        const label stateI,
        const scalarUList& stateValues,
        const scalarUList& rateValues,
        const scalarUList& supportValues,
        scalar& steadyState,
        scalar& tau
    ) const override final;

    virtual bool rushLarsenParametersFromHotPathSupport
    (
        const label cellI,
        const label stateI,
        const scalarUList& stateValues,
        const scalarUList& rateValues,
        const scalarUList& supportValues,
        scalar& steadyState,
        scalar& tau
    ) const override final;

public:

    OverrideTypeName("PerisYagueBatched");

    virtual List<word> supportedTissueTypes() const override final;

    //- Constants and initial states of a tissue, for region heterogeneity
    virtual scalarField constantsForTissue(const label tissueFlag) const
        override final;
    virtual scalarField initialStatesForTissue(const label tissueFlag) const
        override final;
    virtual List<word> supportedDimensions() const override final
    {
        return {};
    }

    PerisYagueBatched
    (
        const dictionary& dict,
        const label nIntegrationPoints,
        const scalar initialDeltaT,
        const Switch solveVmWithinODESolver = false
    );

    virtual ~PerisYagueBatched();

    virtual void solveODE
    (
        const scalar stepStartTime,
        const scalar deltaT,
        const scalarField& Vm,
        scalarField& Im
    ) override;

    virtual void derivatives
    (
        const scalar t,
        const scalarField& y,
        scalarField& dydt
    ) const override final;
};

class PerisYaguecompactBatched final
:
    public PerisYagueBatched
{
    PerisYaguecompactBatched(const PerisYaguecompactBatched&) = delete;
    void operator=(const PerisYaguecompactBatched&) = delete;

public:

    OverrideTypeName("PerisYaguecompactBatched");

    PerisYaguecompactBatched
    (
        const dictionary& dict,
        const label nIntegrationPoints,
        const scalar initialDeltaT,
        const Switch solveVmWithinODESolver = false
    );

    virtual ~PerisYaguecompactBatched() = default;

    virtual void solveODE
    (
        const scalar stepStartTime,
        const scalar deltaT,
        const scalarField& Vm,
        scalarField& Im
    ) override;

protected:

#ifdef HAS_CUDA
    void solveOnDevice
    (
        const scalar stepStartTime,
        const scalar deltaT,
        const scalarField& Vm,
        scalarField& Im
    );

    //- Kernels of a shared cell system (cellOdeModels)
    sharedDeviceKernels sharedDevice() const override;
#endif
};

} // End namespace Foam

#endif

// ************************************************************************* //
