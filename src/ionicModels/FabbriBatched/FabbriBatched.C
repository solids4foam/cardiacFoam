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

#include "FabbriBatched.H"
#include "FabbriStateTables.H"
#include "Fabbri_2017Batch.H"
#include <cmath>

namespace Foam
{
    const ionicModelFamilyInfo& FabbriFamilyInfo();
}


#include "addToRunTimeSelectionTable.H"
#include "Pstream.H"
#include "stimulusIO.H"

#ifdef HAS_CUDA
namespace Foam
{
    void launchFabbriDevice
    (
        batchedDeviceKernel kernel,
        const batchedDeviceArgs& args
    );
}
#endif

namespace Foam
{
    defineTypeNameAndDebug(FabbriBatched, 0);
    addToRunTimeSelectionTable
    (
        ionicModel,
        FabbriBatched,
        dictionary
    );
}

namespace Foam
{
    const ionicModelFamilyInfo& FabbriBatchedInfo()
    {
        static const ionicModelFamilyInfo info = []
        {
            ionicModelFamilyInfo i = FabbriFamilyInfo();
            i.nSupport = NUM_FABBRI_BATCH_SUPPORT;
            i.IionSlot = FABBRI_BATCH_SUPPORT_Iion_cm;
            i.setStateTables<FabbriStateTables>();
            i.initConsts =
                [](double* c, double* r, double* y, label tissue, label, const dictionary& dict)
                {
                    FabbriinitConsts(c, r, y, tissue, dict);
                };
#ifdef HAS_CUDA
            i.deviceLauncher = launchFabbriDevice;
#endif
            i.deviceVariants = batchedDeviceVariant::reuseVoltageGateSupport;
            return i;
        }();
        return info;
    }
}

Foam::FabbriBatched::FabbriBatched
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
        FabbriBatchedInfo()
    )
{
    initialise();
}

Foam::FabbriBatched::~FabbriBatched() = default;


Foam::List<Foam::word> Foam::FabbriBatched::supportedTissueTypes() const
{
    return {"myocyte"};
}


void Foam::FabbriBatched::evaluateState
(
    const scalar modelTime,
    const scalarUList& stateValues,
    scalarUList& rateValues,
    scalarUList& algebraicValues
) const
{
    FabbricomputeVariables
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


void Foam::FabbriBatched::evaluateState
(
    const label cellI,
    const scalar modelTime,
    const scalarUList& stateValues,
    scalarUList& rateValues,
    scalarUList& algebraicValues
) const
{
    scalarField& cellConstants = constants(cellI);
    FabbricomputeVariables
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


void Foam::FabbriBatched::evaluateHotPathState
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

    supportValues[FABBRI_BATCH_SUPPORT_Iion_cm] = algebraics[Iion_cm];

    const FabbriFastStateDerivatives dfdy =
        FabbriFastStateSelfDerivatives
        (
            cellConstants.cdata(),
            stateValues[Ca_i],
            stateValues[Buffer_fCMi],
            stateValues[Buffer_fCMs],
            stateValues[Buffer_fTC],
            stateValues[Buffer_fTMC],
            stateValues[Buffer_fTMM],
            stateValues[SR_O]
        );
    supportValues[FABBRI_BATCH_SUPPORT_dfdy_Ca_i] = dfdy.Ca_i;
    supportValues[FABBRI_BATCH_SUPPORT_dfdy_Ca_sub] = dfdy.Ca_sub;
}


void Foam::FabbriBatched::solveOnHost
(
    const scalar stepStartTime,
    const scalar deltaT,
    const scalarField& Vm,
    scalarField& Im
)
{
    solveODEImpl(*this, stepStartTime, deltaT, Vm, Im);
}


void Foam::FabbriBatched::derivatives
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
