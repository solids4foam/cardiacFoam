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

#include "GrandiBatched.H"
#include "GrandiStateTables.H"
#include "Grandi_2011Batch.H"
#include <cmath>

namespace Foam
{
    const ionicModelFamilyInfo& GrandiFamilyInfo();
}


#include "addToRunTimeSelectionTable.H"
#include "Pstream.H"
#include "stimulusIO.H"

#ifdef HAS_CUDA
namespace Foam
{
    void launchGrandiDevice
    (
        batchedDeviceKernel kernel,
        const batchedDeviceArgs& args
    );
}
#endif

namespace Foam
{
    defineTypeNameAndDebug(GrandiBatched, 0);
    addToRunTimeSelectionTable
    (
        ionicModel,
        GrandiBatched,
        dictionary
    );
}

namespace Foam
{
    const ionicModelFamilyInfo& GrandiBatchedInfo()
    {
        static const ionicModelFamilyInfo info = []
        {
            ionicModelFamilyInfo i = GrandiFamilyInfo();
            i.nSupport = NUM_GRANDI_BATCH_SUPPORT;
            i.IionSlot = GRANDI_BATCH_SUPPORT_Iion_cm;
            i.setStateTables<GrandiStateTables>();
            i.initConsts =
                [](double* c, double* r, double* y, label tissue, label, const dictionary& dict)
                {
                    GrandiinitConsts(c, r, y, tissue, dict);
                };
#ifdef HAS_CUDA
            i.deviceLauncher = launchGrandiDevice;
#endif
            i.deviceVariants = batchedDeviceVariant::reuseVoltageGateSupport;
            return i;
        }();
        return info;
    }
}

Foam::GrandiBatched::GrandiBatched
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
        GrandiBatchedInfo()
    )
{
    initialise();
}

Foam::GrandiBatched::~GrandiBatched() = default;


Foam::List<Foam::word> Foam::GrandiBatched::supportedTissueTypes() const
{
    return {"myocyte"};
}


void Foam::GrandiBatched::evaluateState
(
    const scalar modelTime,
    const scalarUList& stateValues,
    scalarUList& rateValues,
    scalarUList& algebraicValues
) const
{
    GrandicomputeVariables
    (
        modelTime,
        CONSTANTS_.data(),
        rateValues.data(),
        const_cast<scalarUList&>(stateValues).data(),
        algebraicValues.data(),
        tissue(),
        solveVmWithinODESolver(),
        stimulusProtocol()
    );
}


void Foam::GrandiBatched::evaluateState
(
    const label cellI,
    const scalar modelTime,
    const scalarUList& stateValues,
    scalarUList& rateValues,
    scalarUList& algebraicValues
) const
{
    scalarField& cellConstants = constants(cellI);
    GrandicomputeVariables
    (
        modelTime,
        cellConstants.data(),
        rateValues.data(),
        const_cast<scalarUList&>(stateValues).data(),
        algebraicValues.data(),
        tissue(),
        solveVmWithinODESolver(),
        stimulusProtocol()
    );
}


void Foam::GrandiBatched::evaluateHotPathState
(
    const label cellI,
    const scalar modelTime,
    const scalarUList& stateValues,
    scalarUList& rateValues,
    scalarUList& supportValues
) const
{
    scalarField& cellConstants = constants(cellI);
    scalarField algebraics(NUM_ALGEBRAIC, 0.0);
    evaluateState(cellI, modelTime, stateValues, rateValues, algebraics);

    projectGatesToSupport(cellConstants, algebraics, supportValues);

    supportValues[GRANDI_BATCH_SUPPORT_Iion_cm] = algebraics[Iion_cm];

    const GrandiFastStateDerivatives dfdy =
        GrandiFastStateSelfDerivatives
        (
            cellConstants.cdata(),
            stateValues[Ca_i],
            stateValues[Ca_sr],
            stateValues[Csqn],
            stateValues[buffCa_SLL_jn],
            stateValues[buffCa_SLH_jn],
            stateValues[buffCa_SLL_sl],
            stateValues[buffCa_SLH_sl],
            stateValues[ryr_o]
        );
    supportValues[GRANDI_BATCH_SUPPORT_dfdy_Ca_jn] = dfdy.Ca_jn;
    supportValues[GRANDI_BATCH_SUPPORT_dfdy_Ca_sl] = dfdy.Ca_sl;
    supportValues[GRANDI_BATCH_SUPPORT_dfdy_Ca_sr] = dfdy.Ca_sr;
    supportValues[GRANDI_BATCH_SUPPORT_dfdy_Csqn] = dfdy.Csqn;
    supportValues[GRANDI_BATCH_SUPPORT_dfdy_Ca_sr_Csqn] = dfdy.Ca_sr_Csqn;
    supportValues[GRANDI_BATCH_SUPPORT_dfdy_Csqn_Ca_sr] = dfdy.Csqn_Ca_sr;
}


void Foam::GrandiBatched::solveOnHost
(
    const scalar stepStartTime,
    const scalar deltaT,
    const scalarField& Vm,
    scalarField& Im
)
{
    solveODEImpl(*this, stepStartTime, deltaT, Vm, Im);
}


void Foam::GrandiBatched::derivatives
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
