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

#include "monodomainFDAManufacturedBatched.H"
#include "ionicModelIO.H"
#include "ionicSelector.H"
#include "addToRunTimeSelectionTable.H"
#include "Pstream.H"

#ifdef HAS_CUDA
namespace Foam
{
    void launchMonodomainFDAManufacturedDevice
    (
        batchedDeviceKernel kernel,
        const batchedDeviceArgs& args
    );
}
#endif

namespace Foam
{
namespace
{
    const ionicModelFamilyInfo& monodomainFDAManufacturedBatchInfo()
    {
        static const char* const constantNames[NUM_CONSTANTS] =
        {
            "Cm", "Beta", "Chi"
        };
        static const char* const stateNames[NUM_STATES] =
        {
            "V", "u1", "u2", "u3"
        };
        static const char* const algebraicNames[NUM_ALGEBRAIC] =
        {
            "Iion"
        };
        static const ionicModelFamilyInfo info = []
        {
            ionicModelFamilyInfo i
            {
                NUM_CONSTANTS,
                NUM_STATES,
                NUM_ALGEBRAIC,
                constantNames,
                stateNames,
                algebraicNames,
                V,
                -1,
                1000, 1000, 0,
                nullptr
            };
            i.nSupport = NUM_MONODOMAIN_FDA_BATCH_SUPPORT;
            i.IionSlot = MONODOMAIN_FDA_BATCH_SUPPORT_Iion_Cm;
#ifdef HAS_CUDA
            i.deviceLauncher = launchMonodomainFDAManufacturedDevice;
#endif
            return i;
        }();
        return info;
    }
}

defineTypeNameAndDebug(monodomainFDAManufacturedBatched, 0);
addToRunTimeSelectionTable
(
    ionicModel,
    monodomainFDAManufacturedBatched,
    dictionary
);


Foam::monodomainFDAManufacturedBatched::monodomainFDAManufacturedBatched
(
    const dictionary& dict,
    const label nIntegrationPoints,
    const scalar initialDeltaT,
    const Switch solveVmWithinODESolver
)
:
    configuredBatchedIonicModel
    (
        dict,
        nIntegrationPoints,
        initialDeltaT,
        solveVmWithinODESolver,
        NUM_STATES,
        NUM_ALGEBRAIC,
        monodomainFDAManufacturedBatchInfo()
    ),
    manufacturedSourceTermPtr_(nullptr),
    manufacturedSourceChi_(1.0),
    manufacturedSourceCm_(1.0),
    manufacturedSourceStart_(0)
{
    setTissue(ionicSelector::selectDimension(dict, supportedDimensions()));
    CONSTANTS_ = constantsForTissue(tissue());
    applyIonicConstantOverrides();
    setHotPathSupportSize(NUM_MONODOMAIN_FDA_BATCH_SUPPORT);

    const scalarField initialStates = initialStatesForTissue(tissue());
    for (label cellI = 0; cellI < nCells(); ++cellI)
    {
        for (label stateI = 0; stateI < NUM_STATES; ++stateI)
        {
            state(cellI, stateI) = initialStates[stateI];
            rate(cellI, stateI) = 0.0;
        }
    }

    configurePersistentAlgebraics();
    syncAllToIO();
}


Foam::monodomainFDAManufacturedBatched::~monodomainFDAManufacturedBatched() = default;


void Foam::monodomainFDAManufacturedBatched::initConsts
(
    double* constants,
    double* rates,
    double* states,
    const label dimension
) const
{
    if (dimension < 1 || dimension > 3)
    {
        FatalErrorInFunction
            << "Invalid manufactured monodomain dimension " << dimension
            << exit(FatalError);
    }

    for (label i = 0; i < NUM_CONSTANTS; ++i)
    {
        constants[i] = 0.0;
    }
    for (label i = 0; i < NUM_STATES; ++i)
    {
        rates[i] = 0.0;
        states[i] = 0.0;
    }

    constants[Cm] = 2.0;
    constants[Chi] = 3.0;
    constants[Beta] = dimension == 1 ? -1.1 : dimension == 2 ? -5.9 : -8.6;
}


Foam::scalarField
Foam::monodomainFDAManufacturedBatched::constantsForTissue
(
    const label dimension
) const
{
    scalarField constants(NUM_CONSTANTS, 0.0);
    scalarField rates(NUM_STATES, 0.0);
    scalarField states(NUM_STATES, 0.0);
    initConsts(constants.data(), rates.data(), states.data(), dimension);
    return constants;
}


Foam::scalarField
Foam::monodomainFDAManufacturedBatched::initialStatesForTissue
(
    const label dimension
) const
{
    scalarField constants(NUM_CONSTANTS, 0.0);
    scalarField rates(NUM_STATES, 0.0);
    scalarField states(NUM_STATES, 0.0);
    initConsts(constants.data(), rates.data(), states.data(), dimension);
    return states;
}


void Foam::monodomainFDAManufacturedBatched::evaluateState
(
    const scalar modelTime,
    const scalarUList& stateValues,
    scalarUList& rateValues,
    scalarUList& algebraicValues
) const
{
    (void)modelTime;
    const scalar v = stateValues[V];
    const scalar s1 = stateValues[u1];
    const scalar s2 = stateValues[u2];
    const scalar s3 = stateValues[u3];
    const scalar q = s1 + s3 - v;
    const scalar s2sq = s2*s2;
    const scalar vMinusU3 = v - s3;

    rateValues[V] = 0.0;
    rateValues[u1] = q*q*s2sq + 0.5*q*s2sq*vMinusU3;
    rateValues[u2] = -q*s2sq*s2;
    rateValues[u3] = 0.0;
    algebraicValues[Iion] =
        -0.5*CONSTANTS_[Cm]*q*s2sq*vMinusU3
      + (CONSTANTS_[Beta]*vMinusU3)/CONSTANTS_[Chi];
}


void Foam::monodomainFDAManufacturedBatched::evaluateHotPathState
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
        [](auto&&... a) { monodomainFDAManufacturedComputeBatch(a...); },
        cellI, modelTime, stateValues, rateValues, supportValues
    );
}


Foam::scalar
Foam::monodomainFDAManufacturedBatched::manufacturedSourceCorrection
(
    const label cellI
) const
{
    if (!manufacturedSourceTermPtr_)
    {
        return 0.0;
    }

    const label sourceI = manufacturedSourceStart_ + cellI;
    if (sourceI < 0 || sourceI >= manufacturedSourceTermPtr_->size())
    {
        FatalErrorInFunction
            << "Manufactured source index " << sourceI
            << " is outside source field size "
            << manufacturedSourceTermPtr_->size()
            << exit(FatalError);
    }

    return (*manufacturedSourceTermPtr_)[sourceI]
         / (manufacturedSourceChi_*manufacturedSourceCm_);
}


void Foam::monodomainFDAManufacturedBatched::setManufacturedSourceTerm
(
    const scalarField& sourceTerm,
    scalar chi,
    scalar CmValue,
    label sourceStart
)
{
    if (mag(chi*CmValue) <= VSMALL)
    {
        FatalErrorInFunction
            << "Manufactured source correction requires non-zero chi*Cm."
            << exit(FatalError);
    }

    manufacturedSourceTermPtr_ = &sourceTerm;
    manufacturedSourceChi_ = chi;
    manufacturedSourceCm_ = CmValue;
    manufacturedSourceStart_ = sourceStart;
}


void Foam::monodomainFDAManufacturedBatched::solveODE
(
    const scalar stepStartTime,
    const scalar deltaT,
    const scalarField& Vm,
    scalarField& Im
)
{
    batchedIonicModel::solveODE(stepStartTime, deltaT, Vm, Im);
    for (label cellI = 0; cellI < nCells(); ++cellI)
    {
        Im[cellI] += manufacturedSourceCorrection(cellI);
    }
}


void Foam::monodomainFDAManufacturedBatched::solveOnHost
(
    const scalar stepStartTime,
    const scalar deltaT,
    const scalarField& Vm,
    scalarField& Im
)
{
    solveODEImpl(*this, stepStartTime, deltaT, Vm, Im);
}


void Foam::monodomainFDAManufacturedBatched::reactionAdvance(const cellBatch& batch) const
{
    reactionAdvanceImpl(*this, batch);
}


Foam::scalar Foam::monodomainFDAManufacturedBatched::endReaction
(
    label i,
    const cellOdeInputs& input,
    const cellSignals& stage,
    unsigned exchanges
)
{
    return endReactionImpl(*this, i, input, stage, exchanges);
}


void Foam::monodomainFDAManufacturedBatched::evaluateIonicCurrent
(
    const scalar t,
    const scalarField& Vm,
    scalarField& Im
)
{
    configuredBatchedIonicModel::evaluateIonicCurrent(t, Vm, Im);
    for (label cellI = 0; cellI < nCells(); ++cellI)
    {
        Im[cellI] += manufacturedSourceCorrection(cellI);
    }
}


void Foam::monodomainFDAManufacturedBatched::derivatives
(
    const scalar t,
    const scalarField& y,
    scalarField& dydt
) const
{
    scalarField algebraics(NUM_ALGEBRAIC, 0.0);
    evaluateState(t, y, dydt, algebraics);
    if (!solveVmWithinODESolver())
    {
        dydt[V] = activeVmRate();
    }
}

} // End namespace Foam
