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

#include "configuredBatchedIonicModel.H"

namespace Foam
{

void configuredBatchedIonicModel::trialRates
(
    label i, scalar t, const scalar* y, scalar* rates, cellGate* gates
) const
{
    const scalarUList stateValues(const_cast<scalar*>(y), metadata_.nStates);
    scalarUList rateValues(rates, metadata_.nStates);
    rateValues = 0.0;
    scalarField& support = trialSupport_;
    support.setSize(max(activeHotPathSupportSize(!gates), label(1)));
    support = Zero;
    evaluateHotPathStateForCell(i, t, stateValues, rateValues, support);
    if (gates)
    {
        forAll(stateValues, j)
        {
            auto& g = gates[j];
            if (!rushLarsenParametersFromHotPathSupportForCell
                (i, j, stateValues, rateValues, support, g.steady, g.tau))
            {
                g = {};
            }
        }
    }
}

scalar configuredBatchedIonicModel::reactionCurrent
(
    label i, scalar t, const cellSignals& stage, unsigned exchanges
)
{
    const scalar nativeTime = t/metadata_.timeDivisor;
    scalarField& y = reactionStates_;
    scalarField& rates = reactionRates_;
    scalarField& a = reactionAlgebraics_;
    y.setSize(metadata_.nStates);
    rates.setSize(metadata_.nStates);
    a.setSize(metadata_.nAlgebraics);
    rates = Zero;
    a = Zero;
    gatherCellState(i, y);
    // The written rates and algebraics include the troponin feedback
    reaction_.withTroponinRates
    (
        stage, exchanges,
        [&]() { evaluateState(i, nativeTime, y, rates, a); }
    );
    scatterCellRatesAndAlgebraics(i, rates, a);
    setIOEvaluationModelTime(nativeTime);
    markIODirty();
    return ionicCurrentFromEvaluation(a);
}

}
