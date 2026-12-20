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

#include "PerisYagueBatched.H"
#include "PerisYagueStateTables.H"
#include <cmath>

namespace Foam
{
    const ionicModelFamilyInfo& PerisYagueFamilyInfo();
}


#include "addToRunTimeSelectionTable.H"
#include "Pstream.H"
#include "stimulusIO.H"

#ifdef HAS_CUDA
namespace Foam
{
    void launchPerisYagueDevice
    (
        batchedDeviceKernel kernel,
        const batchedDeviceArgs& args
    );
}
#endif

namespace Foam
{
    defineTypeNameAndDebug(PerisYagueBatched, 0);
    addToRunTimeSelectionTable
    (
        ionicModel,
        PerisYagueBatched,
        dictionary
    );
}

namespace Foam
{
    const ionicModelFamilyInfo& PerisYagueBatchedInfo()
    {
        static const ionicModelFamilyInfo info = []
        {
            ionicModelFamilyInfo i = PerisYagueFamilyInfo();
            i.nSupport = NUM_PERISYAGUE_BATCH_SUPPORT;
            i.IionSlot = PERISYAGUE_BATCH_SUPPORT_Iion_cm;
            i.setStateTables<PerisYagueStateTables>();
            i.initConsts =
                [](double* c, double* r, double* y, label tissue, label, const dictionary& dict)
                {
                    PerisYagueinitConsts(c, r, y, tissue, dict);
                };
#ifdef HAS_CUDA
            i.deviceLauncher = launchPerisYagueDevice;
#endif
            i.deviceVariants = batchedDeviceVariant::reuseVoltageGateSupport;
            return i;
        }();
        return info;
    }
}

Foam::PerisYagueBatched::PerisYagueBatched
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
        PerisYagueBatchedInfo()
    )
{
    initialise();
}

Foam::PerisYagueBatched::~PerisYagueBatched() = default;


Foam::List<Foam::word> Foam::PerisYagueBatched::supportedTissueTypes() const
{
    return {"myocyte"};
}


void Foam::PerisYagueBatched::evaluateState
(
    const scalar modelTime,
    const scalarUList& stateValues,
    scalarUList& rateValues,
    scalarUList& algebraicValues
) const
{
    PerisYaguecomputeVariables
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


void Foam::PerisYagueBatched::evaluateState
(
    const label cellI,
    const scalar modelTime,
    const scalarUList& stateValues,
    scalarUList& rateValues,
    scalarUList& algebraicValues
) const
{
    scalarField& cellConstants = constants(cellI);
    PerisYaguecomputeVariables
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


void Foam::PerisYagueBatched::evaluateHotPathState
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

    const scalar Irel =
        cellConstants[AC_krel]
       *stateValues[ryr_u]*stateValues[ryr_u]
       *stateValues[ryr_v]
       *stateValues[ryr_w]
       *(stateValues[calcium_CaRel] - stateValues[calcium_Cai]);

    const scalar Fn =
        1e-12*cellConstants[AC_V_rel]*Irel
      - 5e-13/cellConstants[AC_F]
       *(0.5*algebraics[AV_ICaL] - 0.2*algebraics[AV_INaCa])
       *cellConstants[AC_Cm];

    // Same expressions as PerisYague_2022Batch.H (v_inf_ryr, v_tau_ryr)
    supportValues[PERISYAGUE_BATCH_SUPPORT_gInf_ryr_v] =
        1.0 - divOnePlusExp(1.0, -(Fn - 6.835e-14)/cellConstants[AC_c2]);

    supportValues[PERISYAGUE_BATCH_SUPPORT_tau_ryr_v] =
        1.91
      + divOnePlusExp(2.09, -(Fn - cellConstants[AC_c1])/cellConstants[AC_c2]);

    supportValues[PERISYAGUE_BATCH_SUPPORT_Iion_cm] = algebraics[Iion_cm];
}


void Foam::PerisYagueBatched::solveOnHost
(
    const scalar stepStartTime,
    const scalar deltaT,
    const scalarField& Vm,
    scalarField& Im
)
{
    solveODEImpl(*this, stepStartTime, deltaT, Vm, Im);
}


void Foam::PerisYagueBatched::derivatives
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
