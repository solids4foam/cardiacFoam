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

\*---------------------------------------------------------------------------*/

#include "ToRORd_dynClBatched.H"
#include "ToRORd_dynClStateTables.H"
#include "ToRORd_dynCl_2020Batch.H"
#include "ToRORd_dynCl_2020Names.H"
namespace Foam
{
    const ionicModelFamilyInfo& ToRORd_dynClFamilyInfo();
}
#include "addToRunTimeSelectionTable.H"
#include "ionicModelIO.H"
#include "Pstream.H"


#ifdef HAS_CUDA
namespace Foam
{
    void launchToRORd_dynClDevice
    (
        batchedDeviceKernel kernel,
        const batchedDeviceArgs& args
    );
}
#endif


namespace Foam
{
    defineTypeNameAndDebug(ToRORd_dynClBatched, 0);
    addToRunTimeSelectionTable
    (
        ionicModel,
        ToRORd_dynClBatched,
        dictionary
    );
}

namespace Foam
{
    const ionicModelFamilyInfo& ToRORd_dynClBatchedInfo()
    {
        static const ionicModelFamilyInfo info = []
        {
            ionicModelFamilyInfo i = ToRORd_dynClFamilyInfo();
            i.nSupport = NUM_TORORD_DYNCL_BATCH_SUPPORT;
            i.IionSlot = TORORD_DYNCL_BATCH_SUPPORT_Iion_cm;
            i.setStateTables<ToRORd_dynClStateTables>();
            i.initConsts =
                [](double* c, double* r, double* y, label tissue, label, const dictionary& dict)
                {
                    ToRORd_dynClinitConsts(c, r, y, tissue, dict);
                };
#ifdef HAS_CUDA
            i.deviceLauncher = launchToRORd_dynClDevice;
#endif
            i.deviceVariants = batchedDeviceVariant::reuseVoltageGateSupport;
            return i;
        }();
        return info;
    }
}


Foam::ToRORd_dynClBatched::ToRORd_dynClBatched
(
    const dictionary& dict,
    const label num,
    const scalar initialDeltaT,
    const Switch solveVmWithinODESolver
)
:
    configuredBatchedIonicModel
    (
        dict,
        num,
        initialDeltaT,
        solveVmWithinODESolver,
        NUM_STATES,
        NUM_ALGEBRAIC,
        ToRORd_dynClBatchedInfo()
    )
{
    initialise();
}


Foam::ToRORd_dynClBatched::~ToRORd_dynClBatched() = default;


void Foam::ToRORd_dynClBatched::solveOnHost
(
    const scalar stepStartTime,
    const scalar deltaT,
    const scalarField& Vm,
    scalarField& Im
)
{
    solveODEImpl(*this, stepStartTime, deltaT, Vm, Im);
}


void Foam::ToRORd_dynClBatched::reactionAdvance(const cellBatch& batch) const
{
    reactionAdvanceImpl(*this, batch);
}


Foam::scalar Foam::ToRORd_dynClBatched::endReaction
(
    label i,
    const cellOdeInputs& input,
    const cellSignals& stage,
    unsigned exchanges
)
{
    return endReactionImpl(*this, i, input, stage, exchanges);
}


Foam::List<Foam::word> Foam::ToRORd_dynClBatched::supportedTissueTypes() const
{
    return {"endocardialCells", "mCells", "epicardialCells"};
}


void Foam::ToRORd_dynClBatched::evaluateState
(
    const scalar modelTime,
    const scalarUList& stateValues,
    scalarUList& rateValues,
    scalarUList& algebraicValues
) const
{
    ToRORd_dynClcomputeVariables
    (
        modelTime,
        CONSTANTS_.data(),
        rateValues.data(),
        const_cast<scalarUList&>(stateValues).data(),
        algebraicValues.data(),
        solveVmWithinODESolver(),
        stimulusProtocol()
    );
}


void Foam::ToRORd_dynClBatched::evaluateState
(
    const label cellI,
    const scalar modelTime,
    const scalarUList& stateValues,
    scalarUList& rateValues,
    scalarUList& algebraicValues
) const
{
    scalarField& cellConstants = constants(cellI);

    ToRORd_dynClcomputeVariables
    (
        modelTime,
        cellConstants.data(),
        rateValues.data(),
        const_cast<scalarUList&>(stateValues).data(),
        algebraicValues.data(),
        solveVmWithinODESolver(),
        stimulusProtocol()
    );
}


namespace
{
    //- Write the IKr self-derivatives into the hot-path support
    void writeToRORdIKrChainDerivatives
    (
        const double* constants,
        const Foam::scalarField& algebraics,
        Foam::scalarUList& supportValues
    )
    {
        using namespace Foam;

        const ToRORdIKrChainDerivatives dfdy =
            ToRORdIKrChainSelfDerivatives
            (
                constants,
                ToRORdIKrRates
                {
                    algebraics[AV_alpha],
                    algebraics[AV_beta],
                    algebraics[AV_alpha_2],
                    algebraics[AV_beta_2],
                    algebraics[AV_alpha_i],
                    algebraics[AV_beta_i],
                    algebraics[AV_alpha_C2ToI],
                    algebraics[AV_beta_ItoC2]
                }
            );

        supportValues[TORORD_DYNCL_BATCH_SUPPORT_dfdy_IKr_C1] = dfdy.C1;
        supportValues[TORORD_DYNCL_BATCH_SUPPORT_dfdy_IKr_C2] = dfdy.C2;
        supportValues[TORORD_DYNCL_BATCH_SUPPORT_dfdy_IKr_C3] = dfdy.C3;
        supportValues[TORORD_DYNCL_BATCH_SUPPORT_dfdy_IKr_O] = dfdy.O;
        supportValues[TORORD_DYNCL_BATCH_SUPPORT_dfdy_IKr_I] = dfdy.I;
    }
}


void Foam::ToRORd_dynClBatched::evaluateHotPathState
(
    const label cellI,
    const scalar modelTime,
    const scalarUList& stateValues,
    scalarUList& rateValues,
    scalarUList& supportValues
) const
{
    evaluateHotPathKernel
    (
        [](auto&&... a) { ToRORd_dynClComputeVariablesBatch(a...); },
        cellI, modelTime, stateValues, rateValues, supportValues
    );
}


void Foam::ToRORd_dynClBatched::derivatives
(
    const scalar t,
    const scalarField& y,
    scalarField& dydt
) const
{
    scalarField algebraics(NUM_ALGEBRAIC, 0.0);
    evaluateState(t, y, dydt, algebraics);
}


// ************************************************************************* //
