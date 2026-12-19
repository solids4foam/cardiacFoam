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

#include "LandNiederer.H"
#include "LandNiederer_2017.H"
#include "addToRunTimeSelectionTable.H"
#include "error.H"
#include "fvcGrad.H"
#include "restartStateIO.H"

#include <fstream>

namespace Foam
{

defineTypeNameAndDebug(LandNiederer, 0);
addToRunTimeSelectionTable(activeTensionModel, LandNiederer, dictionary);


const char* const* LandNiederer::ioConstantNames() const
{
    return LandNiedererCONSTANTS_NAMES;
}


const char* const* LandNiederer::ioStateNames() const
{
    return regions_ > 1 ? stateNames_.data() : LandNiedererSTATES_NAMES;
}


const char* const* LandNiederer::ioAlgebraicNames() const
{
    return
        regions_ > 1
      ? algebraicNames_.data()
      : LandNiedererALGEBRAIC_NAMES;
}


void LandNiederer::setRegionNames()
{
    // Reserve first: the name pointers below point into nameStore_
    nameStore_.reserve(regions_*(NUM_STATES + NUM_ALGEBRAIC) + 1);
    for (label r = 0; r < regions_; ++r)
    {
        const std::string suffix = "_region" + std::to_string(r + 1);
        for (label j = 0; j < NUM_STATES; ++j)
        {
            nameStore_.push_back(LandNiedererSTATES_NAMES[j] + suffix);
            stateNames_.push_back(nameStore_.back().c_str());
        }
    }
    for (label r = 0; r < regions_; ++r)
    {
        const std::string suffix = "_region" + std::to_string(r + 1);
        for (label j = 0; j < NUM_ALGEBRAIC; ++j)
        {
            nameStore_.push_back(LandNiedererALGEBRAIC_NAMES[j] + suffix);
            algebraicNames_.push_back(nameStore_.back().c_str());
        }
    }
    nameStore_.push_back(LandNiedererALGEBRAIC_NAMES[AV_Ta]);
    algebraicNames_.push_back(nameStore_.back().c_str());
}


scalar LandNiederer::regionCalcium(const cellSignals& stage, label r) const
{
    if (regions_ == 1)
    {
        return stage[CouplingSignal::CAI];
    }
    return
        r == 0
      ? stage[CouplingSignal::CAI_REGION_1]
      : stage[CouplingSignal::CAI_REGION_2];
}


scalar LandNiederer::regionFraction(const cellSignals& stage, label r) const
{
    if (regions_ == 1)
    {
        return 1;
    }
    const scalar f = stage[CouplingSignal::REGION_1_FRACTION];
    return r == 0 ? f : 1 - f;
}


void LandNiederer::requireOneRegion(const char* path) const
{
    if (regions_ > 1)
    {
        FatalErrorInFunction
            << "LandNiederer with calciumRegions " << regions_
            << " runs only in a shared cell system with the ionic model"
            << " (activeTensionSignal electro or localCells), not in "
            << path << exit(FatalError);
    }
}


void LandNiederer::updateDerivedConstants()
{
    CONSTANTS_[AC_k_ws] = 0.004 * CONSTANTS_[AC_mu];
    CONSTANTS_[AC_k_uw] = 0.026 * CONSTANTS_[AC_nu];

    CONSTANTS_[AC_cdw] =
        CONSTANTS_[AC_phi]
      * CONSTANTS_[AC_k_uw]
      * (1.0 - CONSTANTS_[AC_dr])
      * (1.0 - CONSTANTS_[AC_wfrac])
      / ((1.0 - CONSTANTS_[AC_dr]) * CONSTANTS_[AC_wfrac]);

    CONSTANTS_[AC_cds] =
        CONSTANTS_[AC_phi]
      * CONSTANTS_[AC_k_ws]
      * (1.0 - CONSTANTS_[AC_dr])
      * CONSTANTS_[AC_wfrac]
      / CONSTANTS_[AC_dr];

    CONSTANTS_[AC_k_wu] =
        CONSTANTS_[AC_k_uw]
      * (1.0 / CONSTANTS_[AC_wfrac] - 1.0)
      - CONSTANTS_[AC_k_ws];

    CONSTANTS_[AC_k_su] =
        CONSTANTS_[AC_k_ws]
      * (1.0 / CONSTANTS_[AC_dr] - 1.0)
      * CONSTANTS_[AC_wfrac];

    CONSTANTS_[AC_A] =
        (0.25 * CONSTANTS_[AC_TOT_A])
      / ((1.0 - CONSTANTS_[AC_dr]) * CONSTANTS_[AC_wfrac]
         + CONSTANTS_[AC_dr])
      * (CONSTANTS_[AC_dr] / 0.25);

    CONSTANTS_[AC_XSSS] = CONSTANTS_[AC_dr] * 0.5;
    CONSTANTS_[AC_XWSS] =
        (1.0 - CONSTANTS_[AC_dr]) * CONSTANTS_[AC_wfrac] * 0.5;

    CONSTANTS_[AC_ktm_block] =
        CONSTANTS_[AC_ktm_unblock]
      * std::pow(CONSTANTS_[AC_perm50], CONSTANTS_[AC_nperm])
      * 0.5
      / (0.5 - CONSTANTS_[AC_XSSS] - CONSTANTS_[AC_XWSS]);
}


LandNiederer::LandNiederer
(
    const dictionary& dict,
    const label nIntegrationPoints
)
:
    activeTensionModel(dict, nIntegrationPoints),
    odeSolver_(),
    STATES_(nIntegrationPoints),
    ALGEBRAIC_(nIntegrationPoints),
    RATES_(nIntegrationPoints),
    CONSTANTS_(NUM_CONSTANTS, 0.0),
    prevLambda_(nIntegrationPoints, 1.0),
    maxLambdaRate_(dict.lookupOrDefault<scalar>("maxLambdaRate", 20.0)),
    currentLambda_(1.0),
    currentLambdaRate_(0.0),
    regions_(dict_.lookupOrDefault<label>("calciumRegions", 1))
{
    if (maxLambdaRate_ <= 0.0)
    {
        FatalErrorInFunction
            << "LandNiederer maxLambdaRate must be positive, got "
            << maxLambdaRate_ << exit(FatalError);
    }
    if (regions_ != 1 && regions_ != 2)
    {
        FatalIOErrorInFunction(dict_)
            << "calciumRegions must be 1 or 2, got " << regions_
            << exit(FatalIOError);
    }
    if (regions_ > 1)
    {
        setRegionNames();
    }

    scalarField protoStates(NUM_STATES, 0.0);
    scalarField protoRates(NUM_STATES, 0.0);

    LandNiederer2017initConsts
    (
        CONSTANTS_.data(),
        protoRates.data(),
        protoStates.data()
    );

    if (dict_.found("constants"))
    {
        const dictionary& constants = dict_.subDict("constants");
        for (label constantI = 0; constantI < NUM_CONSTANTS; ++constantI)
        {
            const word name(LandNiedererCONSTANTS_NAMES[constantI]);
            if (constants.found(name))
            {
                CONSTANTS_[constantI] = constants.get<scalar>(name);
            }
        }
        updateDerivedConstants();
    }

    if (dict_.found("initialStates"))
    {
        const dictionary& initialStates = dict_.subDict("initialStates");
        for (label stateI = 0; stateI < NUM_STATES; ++stateI)
        {
            const word name(LandNiedererSTATES_NAMES[stateI]);
            if (initialStates.found(name))
            {
                protoStates[stateI] = initialStates.get<scalar>(name);
            }
        }
    }

    // Every region starts from the same states
    scalarField regionStates(regions_*NUM_STATES);
    forAll(regionStates, j)
    {
        regionStates[j] = protoStates[j % NUM_STATES];
    }

    forAll(STATES_, integrationPtI)
    {
        STATES_.set(integrationPtI, new scalarField(regionStates));
        ALGEBRAIC_.set
        (
            integrationPtI,
            new scalarField(ioNumAlgebraic(), 0.0)
        );
        RATES_.set
        (
            integrationPtI, new scalarField(regions_*NUM_STATES, 0.0)
        );
    }

    const dictionary& solverDict =
        cellIntegrationPlan::adaptiveSettings(dict_);
    odeSolver_ = cellIntegrator::New(*this, solverDict);
}


activeTensionModel::Requirements LandNiederer::requirements() const
{
    Requirements requirements;
    requirements.needCai = true;
    requirements.needsLambda = true;
    return requirements;
}


void LandNiederer::cellRates
(
    label, scalar t, const scalar* y, scalar* rates, const cellOdeInputs& input,
    cellSignals& stage, unsigned, cellGate*
) const
{
    scalar ta = 0;
    for (label r = 0; r < regions_; ++r)
    {
        scalar a[NUM_ALGEBRAIC] = {};
        LandNiederer2017evaluate
        (
            t, CONSTANTS_.data(), y + r*NUM_STATES, rates + r*NUM_STATES, a,
            scaledDriveSignal(regionCalcium(stage, r)),
            stage[CouplingSignal::STRETCH], limitedStretchRate(stage)
        );
        ta += regionFraction(stage, r)*a[AV_Ta];
    }
    stage[CouplingSignal::ACTIVE_TENSION] = ta;
    if (regions_ > 1)
    {
        stage[CouplingSignal::TROPONIN_BINDING_RATE_REGION_1] = rates[TRPN];
        stage[CouplingSignal::TROPONIN_BINDING_RATE_REGION_2] =
            rates[NUM_STATES + TRPN];
    }
    else
    {
        stage[CouplingSignal::TROPONIN_BINDING_RATE] = rates[TRPN];
    }
}

void LandNiederer::acceptReaction
(
    label i, scalar t, const cellOdeInputs& input, const cellSignals& stage
)
{
    prevLambda_[i] = stage[CouplingSignal::STRETCH];
    scalarField& algebraic = ALGEBRAIC_[i];
    scalar ta = 0;
    for (label r = 0; r < regions_; ++r)
    {
        const scalar cai = regionCalcium(stage, r);
        if (cai < 0)
        {
            FatalErrorInFunction
                << "LandNiederer requires a non-negative Ca_i, got " << cai
                << " mM in calcium region " << r + 1
                << " at integration point " << i << '.' << exit(FatalError);
        }
        scalar* a = algebraic.data() + r*NUM_ALGEBRAIC;
        LandNiederer2017evaluate
        (
            t, CONSTANTS_.data(), STATES_[i].cdata() + r*NUM_STATES,
            RATES_[i].data() + r*NUM_STATES, a, scaledDriveSignal(cai),
            stage[CouplingSignal::STRETCH], limitedStretchRate(stage)
        );
        ta += regionFraction(stage, r)*a[AV_Ta];
    }
    algebraic[tensionIndex()] = ta;
}

void LandNiederer::derivatives
(
    const scalar t,
    const scalarField& y,
    scalarField& dydt
) const
{
    scalarField algebraic(NUM_ALGEBRAIC, 0.0);
    algebraic[AV_Cai] = currentDriveSignal_;
    algebraic[AV_lambda] = currentLambda_;
    algebraic[AV_lambda_rate] = currentLambdaRate_ * 1.0e-3;

    LandNiederer2017computeVariables
    (
        t,
        CONSTANTS_.data(),
        dydt.data(),
        const_cast<scalarField&>(y).data(),
        algebraic.data()
    );
}


void LandNiederer::jacobian
(
    const scalar,
    const scalarField&,
    scalarField&,
    scalarSquareMatrix&
) const
{
    notImplemented
    (
        "LandNiederer::jacobian — use an explicit ODE solver (for example RKF45)"
    );
}


void LandNiederer::solveAtPoint
(
    const label i,
    const scalar driveVal,
    const scalar lambda,
    scalar& Ta
)
{
    requireOneRegion("the tension-only solve");
    if (driveVal < 0.0)
    {
        FatalErrorInFunction
            << "LandNiederer requires a non-negative Ca_i, got " << driveVal
            << " uM at integration point " << i << '.' << exit(FatalError);
    }

    scalar lambdaRate = 0.0;
    if (currentDt_ > SMALL)
    {
        lambdaRate = (lambda - prevLambda_[i])/currentDt_;
        lambdaRate = max(min(lambdaRate, maxLambdaRate_), -maxLambdaRate_);
    }
    prevLambda_[i] = lambda;

    currentDriveSignal_ = driveVal;
    currentLambda_ = lambda;
    currentLambdaRate_ = lambdaRate;

    scalarField& states = STATES_[i];
    scalarField& algebraic = ALGEBRAIC_[i];
    scalarField& rates = RATES_[i];

    algebraic[AV_Cai] = driveVal;
    algebraic[AV_lambda] = lambda;
    algebraic[AV_lambda_rate] = lambdaRate * 1.0e-3;

    const scalar tStart = scaledTime(currentT_);
    const scalar tEnd = scaledTime(currentT_ + currentDt_);
    scalar step = scaledTime(currentDt_);
    odeSolver_->solve(tStart, tEnd, states, step);

    LandNiederer2017computeVariables
    (
        tEnd,
        CONSTANTS_.data(),
        rates.data(),
        states.data(),
        algebraic.data()
    );

    // Expose active tension only.
    Ta = algebraic[AV_Ta];
}


void LandNiederer::checkpointCouplingState()
{
    couplingStates_.setSize(STATES_.size());
    forAll(STATES_, i) couplingStates_[i] = STATES_[i];
    couplingPrevLambda_ = prevLambda_;
}

void LandNiederer::restoreCouplingState()
{
    if (couplingStates_.size() != STATES_.size())
    {
        FatalErrorInFunction << "No Land coupling checkpoint." << exit(FatalError);
    }
    forAll(STATES_, i) STATES_[i] = couplingStates_[i];
    prevLambda_ = couplingPrevLambda_;
}

bool LandNiederer::readRestartState(const fvMesh& mesh)
{
    const fileName statePath = restartStateIO::path(mesh, "LandNiedererState");
    if (!isFile(statePath))
    {
        return false;
    }

    std::ifstream input(statePath.c_str(), std::ios::binary);
    if (!input)
    {
        FatalErrorInFunction
            << "Cannot read restart state file " << statePath << exit(FatalError);
    }
    restartStateIO::validateHeader
    (
        "LandNiederer", regions_*NUM_STATES + 1, STATES_.size(), input,
        statePath
    );

    forAll(STATES_, integrationPtI)
    {
        forAll(STATES_[integrationPtI], stateI)
        {
            STATES_[integrationPtI][stateI] =
                restartStateIO::readScalar(input, statePath);
            restartStateIO::checkValue(STATES_[integrationPtI][stateI], statePath);
        }
        prevLambda_[integrationPtI] = restartStateIO::readScalar(input, statePath);
        restartStateIO::checkValue(prevLambda_[integrationPtI], statePath);
    }

    scalarField stretch(prevLambda_);
    if (mesh.foundObject<volVectorField>("D"))
    {
        const auto& D = mesh.lookupObject<volVectorField>("D");
        const auto& f0 = mesh.lookupObject<volVectorField>("f0");
        const volTensorField gradD(fvc::grad(D));
        forAll(stretch, i)
        {
            const tensor F(I + gradD[i].T());
            stretch[i] = mag(F & f0[i]);
        }
    }
    const scalar t = scaledTime(mesh.time().value());

    forAll(STATES_, integrationPtI)
    {
        const scalar lambda = stretch[integrationPtI];
        scalarField& algebraic = ALGEBRAIC_[integrationPtI];

        // Region calcium and fraction come from the ionic model
        cellSignals stage;
        if (regions_ > 1)
        {
            for
            (
                const CouplingSignal s
              : {
                    CouplingSignal::CAI_REGION_1,
                    CouplingSignal::CAI_REGION_2,
                    CouplingSignal::REGION_1_FRACTION
                }
            )
            {
                stage[s] = provider().signal(integrationPtI, s);
            }
        }
        else
        {
            stage[CouplingSignal::CAI] =
                provider().signal(integrationPtI, driveSignal());
        }

        scalar ta = 0;
        for (label r = 0; r < regions_; ++r)
        {
            scalar* a = algebraic.data() + r*NUM_ALGEBRAIC;
            a[AV_Cai] = scaledDriveSignal(regionCalcium(stage, r));
            a[AV_lambda] = lambda;
            a[AV_lambda_rate] = 0.0;
            LandNiederer2017computeVariables
            (
                t,
                CONSTANTS_.data(),
                RATES_[integrationPtI].data() + r*NUM_STATES,
                STATES_[integrationPtI].data() + r*NUM_STATES,
                a
            );
            ta += regionFraction(stage, r)*a[AV_Ta];
        }
        algebraic[tensionIndex()] = ta;
    }

    return true;
}


void LandNiederer::writeRestartState(const fvMesh& mesh) const
{
    const fileName statePath = restartStateIO::path(mesh, "LandNiedererState");
    std::ofstream output(statePath.c_str(), std::ios::binary | std::ios::trunc);
    if (!output)
    {
        FatalErrorInFunction
            << "Cannot write restart state file " << statePath << exit(FatalError);
    }
    restartStateIO::writeHeader
    (
        "LandNiederer", regions_*NUM_STATES + 1, STATES_.size(), output
    );

    forAll(STATES_, integrationPtI)
    {
        forAll(STATES_[integrationPtI], stateI)
        {
            restartStateIO::checkValue(STATES_[integrationPtI][stateI], statePath);
            restartStateIO::writeScalar
            (
                output, STATES_[integrationPtI][stateI], statePath
            );
        }
        restartStateIO::checkValue(prevLambda_[integrationPtI], statePath);
        restartStateIO::writeScalar(output, prevLambda_[integrationPtI], statePath);
    }
}


bool LandNiederer::restartTension(scalarField& Ta) const
{
    if (Ta.size() != ALGEBRAIC_.size())
    {
        return false;
    }

    forAll(Ta, integrationPtI)
    {
        Ta[integrationPtI] = ALGEBRAIC_[integrationPtI][tensionIndex()];
    }
    return true;
}

} // End namespace Foam

// ************************************************************************* //
