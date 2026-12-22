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

#include "cellOdeModel.H"

namespace Foam
{

void cellOdeModel::publishBatch(const cellBatch& batch) const
{
    if (!stateSignals()) return;
    const cellStateView& view = *batch.view;
    scalarField y(view.size());
    for (label k=0; k<batch.count; ++k)
    {
        forAll(y, j) y[j] = view.value(batch.first+k, j);
        publishCell(y.cdata(), batch.signals[k]);
    }
}

void cellOdeModel::batchRates(const cellBatch& batch) const
{
    const cellStateView& view = *batch.view;
    scalarField y(view.size()), rates(view.size());
    for (label k=0; k<batch.count; ++k)
    {
        const label i = batch.first+k;
        forAll(y, j) y[j] = view.value(i, j);
        cellRates
        (
            view.point(i), batch.time, y.cdata(), rates.data(), batch.inputs[k],
            batch.signals[k], batch.exchanges
        );
        forAll(y, j) view.rates[view.offset(i, j)] = rates[j];
    }
}

void cellOdeModel::advanceBatch
(
    const cellBatch& batch, scalar h, cellOdeMethods::method
) const
{
    const cellStateView& view = *batch.view;
    for (label j=0; j<view.size(); ++j)
    {
        for (label k=0; k<batch.count; ++k)
        {
            const label i = batch.first+k;
            view.value(i, j) += h*view.rate(i, j);
        }
    }
}

}
