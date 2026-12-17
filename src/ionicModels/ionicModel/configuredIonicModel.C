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

#include "configuredIonicModel.H"
#include <algorithm>

namespace Foam
{

void configuredIonicModel::standaloneBlock::initialiseCell
(
    label i, scalar* y, unsigned
) const
{
    const auto& state = model_.STATES_[i];
    std::copy(state.begin(), state.end(), y);
}

void configuredIonicModel::standaloneBlock::cellRates
(
    label i, scalar t, const scalar* y, scalar* rates,
    const cellOdeInputs&, cellOdeCoupling&, unsigned, cellGate*
) const
{
    model_.nativeRates(i, t, y, rates);
}

void configuredIonicModel::derivatives
(
    scalar t, const scalarField& y, scalarField& rates
) const
{
    nativeRates(activeIntegrationPoint_, t, y.cdata(), rates.data());
}

void configuredIonicModel::solveODE
(
    scalar start, scalar dt, const scalarField& Vm, scalarField& Im
)
{
    const label count = STATES_.size();
    if (Im.size() != count || (!solveVmWithinODESolver() && Vm.size() != count))
    {
        FatalErrorInFunction << "Ionic field size mismatch" << exit(FatalError);
    }
    if (count && !group_)
    {
        cellOdeLayout layout;
        layout.groups = count;
        group_.reset(new cellIntegrationGroup({&standalone_}, dict(), layout, &STATES_));
    }
    const auto& u = familyInfo();
    const scalar from = u.modelTime(start);
    const scalar to = u.modelTime(start+dt);
    const scalar interval = u.modelTime(dt);
    const label sample = sampleIntegrationPoint(count);
    forAll(STATES_, i)
    {
        group_->selectGroup(i);
        activeIntegrationPoint_ = i;
        if (!solveVmWithinODESolver())
        {
            STATES_[i][u.voltageStateI] = u.prescribedVm(Vm[i]);
        }
        // Keep the native rate conversion independent of the model clock.
        if (u.spanMv == 1) setActiveVmRate(i);
        else setActiveVmRate(i, u.vmInputScale(), 1000);
        scalar& h = step()[i];
        h = min(h, interval);
        if (i == sample && u.spanMv != 1) debugPrintFields(i, from, to, h);
        group_->advancePoint(0, from, to, h);
        Im[i] = finishPoint(i, to);
        if (i == sample) debugPrintFields(i, from, to, h);
    }
    clearVmRate();
}

}
