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
    Foam::GrandiBatched

Description
    Batched GPU-oriented wrapper for the Grandi 2011 ionic model.

Author
    Simao Nieto de Castro, UCD.

SourceFiles
    GrandiBatched.C
\*---------------------------------------------------------------------------*/

#ifndef GrandiBatched_H
#define GrandiBatched_H

#include "configuredBatchedIonicModel.H"
#include "Grandi_2011Names.H"
#include "StimulusProtocolPOD.H"
#include "overrideTypeName.H"
#include "volFields.H"

#ifdef HAS_CUDA
#include "batchedIonicCoreCUDA.H"
#endif

namespace Foam
{

class GrandiBatched
:
    public configuredBatchedIonicModel
{
    template<class Model>
    friend class BatchedKernelModelHooksView;

    GrandiBatched(const GrandiBatched&) = delete;
    void operator=(const GrandiBatched&) = delete;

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

    virtual bool coupledPairSupport
    (
        const label pairI,
        label& stateA,
        label& stateB,
        label& slotAA,
        label& slotAB,
        label& slotBA,
        label& slotBB
    ) const override final;

    virtual bool selfDerivativeFromHotPathSupport
    (
        const label stateI,
        const scalarUList& supportValues,
        scalar& selfDerivative
    ) const override final;

public:

    OverrideTypeName("GrandiBatched");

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

    GrandiBatched
    (
        const dictionary& dict,
        const label nIntegrationPoints,
        const scalar initialDeltaT,
        const Switch solveVmWithinODESolver = false
    );

    virtual ~GrandiBatched();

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

class GrandicompactBatched final
:
    public GrandiBatched
{
    GrandicompactBatched(const GrandicompactBatched&) = delete;
    void operator=(const GrandicompactBatched&) = delete;

public:

    OverrideTypeName("GrandicompactBatched");

    GrandicompactBatched
    (
        const dictionary& dict,
        const label nIntegrationPoints,
        const scalar initialDeltaT,
        const Switch solveVmWithinODESolver = false
    );

    virtual ~GrandicompactBatched() = default;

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
