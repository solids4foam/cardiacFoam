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

#include "AlievPanfilovBatched.H"
#include "AlievPanfilov_1996Batch.H"
#include "AlievPanfilovStateTables.H"
#include <cmath>

namespace Foam
{
    const ionicModelFamilyInfo& AlievPanfilovFamilyInfo();
}

#include "addToRunTimeSelectionTable.H"
#include "Pstream.H"
#include "stimulusIO.H"

#ifdef HAS_CUDA
namespace Foam
{
    void launchAlievPanfilovDevice
    (
        batchedDeviceKernel kernel,
        const batchedDeviceArgs& args
    );
}
#endif

namespace Foam
{
    defineTypeNameAndDebug(AlievPanfilovBatched, 0);
    addToRunTimeSelectionTable
    (
        ionicModel,
        AlievPanfilovBatched,
        dictionary
    );
}

namespace Foam
{
    const ionicModelFamilyInfo& AlievPanfilovBatchedInfo()
    {
        static const ionicModelFamilyInfo info = []
        {
            ionicModelFamilyInfo i = AlievPanfilovFamilyInfo();
            i.nSupport = NUM_ALIEVPANFILOV_BATCH_SUPPORT;
            i.IionSlot = ALIEVPANFILOV_BATCH_SUPPORT_Iion_cm;
            i.IionScale = 100.0;
            i.setStateTables<AlievPanfilovStateTables>();
            i.initConsts =
                [](double* c, double* r, double* y, label tissue, label, const dictionary& dict)
                {
                    AlievPanfilovinitConsts(c, r, y, tissue, dict);
                };
#ifdef HAS_CUDA
            i.deviceLauncher = launchAlievPanfilovDevice;
#endif
            i.deviceVariants = 0;
            return i;
        }();
        return info;
    }
}

Foam::AlievPanfilovBatched::AlievPanfilovBatched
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
        AlievPanfilovBatchedInfo()
    )
{
    initialise();
}

Foam::AlievPanfilovBatched::~AlievPanfilovBatched() = default;


Foam::List<Foam::word>
Foam::AlievPanfilovBatched::supportedTissueTypes() const
{
    return {"myocyte"};
}


void Foam::AlievPanfilovBatched::evaluateState
(
    const scalar modelTime,
    const scalarUList& stateValues,
    scalarUList& rateValues,
    scalarUList& algebraicValues
) const
{
    AlievPanfilovcomputeVariables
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


void Foam::AlievPanfilovBatched::evaluateState
(
    const label cellI,
    const scalar modelTime,
    const scalarUList& stateValues,
    scalarUList& rateValues,
    scalarUList& algebraicValues
) const
{
    scalarField& cellConstants = constants(cellI);
    AlievPanfilovcomputeVariables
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


void Foam::AlievPanfilovBatched::evaluateHotPathState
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

    supportValues[ALIEVPANFILOV_BATCH_SUPPORT_tau_recovery_r] =
        1.0/algebraics[AV_eps];
    supportValues[ALIEVPANFILOV_BATCH_SUPPORT_gInf_recovery_r] =
        -cellConstants[AC_k]*stateValues[u]
       *(stateValues[u] - (cellConstants[AC_a] + 1.0));
    supportValues[ALIEVPANFILOV_BATCH_SUPPORT_Iion_cm] =
        algebraics[Iion_cm];
}


void Foam::AlievPanfilovBatched::solveOnHost
(
    const scalar stepStartTime,
    const scalar deltaT,
    const scalarField& Vm,
    scalarField& Im
)
{
    solveODEImpl(*this, stepStartTime, deltaT, Vm, Im);
}


void Foam::AlievPanfilovBatched::derivatives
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
