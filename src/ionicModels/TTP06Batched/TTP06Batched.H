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
    Foam::TTP06Batched

Description
    Batched ten Tusscher-Panfilov 2006 ionic model (TTP06), on the host and
    on a CUDA device.

Author
    Simao Nieto de Castro, UCD.

SourceFiles
    TTP06Batched.C
\*---------------------------------------------------------------------------*/

#ifndef TTP06Batched_H
#define TTP06Batched_H

#include "configuredBatchedIonicModel.H"
#include "OFstream.H"
#include "volFields.H"
#include "TTP06_2006Names.H"
#include "TTP06_2006Batch.H"
#include "StimulusProtocolPOD.H"
#include "overrideTypeName.H"

#ifdef HAS_CUDA
#include "batchedIonicCoreCUDA.H"
#endif

namespace Foam
{

class TTP06Batched final
:
    public configuredBatchedIonicModel
{
    template<class Model, class FieldBuffer>
    friend class BatchedKernelModelPolicy;

    TTP06Batched(const TTP06Batched&) = delete;
    void operator=(const TTP06Batched&) = delete;

protected:

    virtual scalar ionicCurrentFromEvaluation
    (
        const scalarUList& algebraicValues
    ) const override final
    {
        return algebraicValues[Iion_cm];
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
        const label cellI,
        const scalar modelTime,
        const scalarUList& stateValues,
        scalarUList& rateValues,
        scalarUList& supportValues
    ) const override final;

    virtual void evaluateHotPathWithSignals
    (
        const label cellI,
        const scalar modelTime,
        const scalarUList& stateValues,
        scalarUList& rateValues,
        scalarUList& supportValues,
        const scalar* signals
    ) const override final;

public:

    OverrideTypeName("TTP06compactBatched");

    virtual List<word> supportedTissueTypes() const override final;
    virtual List<word> supportedDimensions() const override final
    {
        return {};
    }

    TTP06Batched
    (
        const dictionary& dict,
        const label nIntegrationPoints,
        const scalar initialDeltaT,
        const Switch solveVmWithinODESolver = false
    );

    virtual ~TTP06Batched();

    virtual void solveOnHost
    (
        const scalar stepStartTime,
        const scalar deltaT,
        const scalarField& Vm,
        scalarField& Im
    ) override;

    virtual void reactionAdvance(const cellBatch&) const override;

    virtual scalar endReaction
    (
        label i,
        const cellOdeInputs& input,
        const cellSignals& stage,
        unsigned exchanges
    ) override;

    virtual void derivatives
    (
        const scalar t,
        const scalarField& y,
        scalarField& dydt
    ) const override final;


};


} // End namespace Foam

#endif

// ************************************************************************* //
