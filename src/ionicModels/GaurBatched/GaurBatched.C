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

#include "GaurBatched.H"
#include "GaurStateTables.H"
#include "Gaur_2021Batch.H"
#include "Gaur_2021Names.H"

namespace Foam
{
    const ionicModelFamilyInfo& GaurFamilyInfo();
}
#include "addToRunTimeSelectionTable.H"
#include "ionicModelIO.H"
#include "stimulusIO.H"
#include "Pstream.H"

#ifdef HAS_CUDA
namespace Foam
{
    void launchGaurDevice
    (
        batchedDeviceKernel kernel,
        const batchedDeviceArgs& args
    );
}
#endif

namespace Foam
{
    defineTypeNameAndDebug(GaurBatched, 0);
    addToRunTimeSelectionTable
    (
        ionicModel,
        GaurBatched,
        dictionary
    );
}

namespace Foam
{
    const ionicModelFamilyInfo& GaurBatchedInfo()
    {
        static const ionicModelFamilyInfo info = []
        {
            ionicModelFamilyInfo i = GaurFamilyInfo();
            i.nSupport = NUM_GAUR_BATCH_SUPPORT;
            i.IionSlot = GAUR_BATCH_SUPPORT_Iion_cm;
            i.setStateTables<GaurStateTables>();
            i.initConsts =
                [](double* c, double* r, double* y, label tissue, label, const dictionary& dict)
                {
                    GaurinitConsts(c, r, y, tissue, dict);
                };
#ifdef HAS_CUDA
            i.deviceLauncher = launchGaurDevice;
#endif
            i.deviceVariants = batchedDeviceVariant::reuseVoltageGateSupport;
            return i;
        }();
        return info;
    }
}


Foam::GaurBatched::GaurBatched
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
        GaurBatchedInfo()
    )
{
    initialise();
}


Foam::GaurBatched::~GaurBatched() = default;


void Foam::GaurBatched::solveOnHost
(
    const scalar stepStartTime,
    const scalar deltaT,
    const scalarField& Vm,
    scalarField& Im
)
{
    solveODEImpl(*this, stepStartTime, deltaT, Vm, Im);
}


Foam::List<Foam::word> Foam::GaurBatched::supportedTissueTypes() const
{
    return {"myocyte"};
}


void Foam::GaurBatched::evaluateState
(
    const scalar modelTime,
    const scalarUList& stateValues,
    scalarUList& rateValues,
    scalarUList& algebraicValues
) const
{
    GaurcomputeVariables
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


void Foam::GaurBatched::evaluateState
(
    const label cellI,
    const scalar modelTime,
    const scalarUList& stateValues,
    scalarUList& rateValues,
    scalarUList& algebraicValues
) const
{
    scalarField& cellConstants = constants(cellI);
    GaurcomputeVariables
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


void Foam::GaurBatched::evaluateHotPathState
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

    const scalar alpha = algebraics[AV_alpha_aa];
    const scalar beta = algebraics[AV_beta_aa];
    const scalar sum = alpha + beta;
    if (sum > VSMALL && std::isfinite(sum))
    {
        supportValues[GAUR_BATCH_SUPPORT_tau_aa] = 1.0/sum;
        supportValues[GAUR_BATCH_SUPPORT_gInf_aa] = alpha/sum;
    }

    supportValues[GAUR_BATCH_SUPPORT_Iion_cm] = algebraics[Iion_cm];
}


void Foam::GaurBatched::derivatives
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
