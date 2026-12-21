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

namespace Foam
{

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
    const auto& u = familyInfo();
    const scalar from = u.modelTime(start);
    const scalar to = u.modelTime(start+dt);
    const scalar interval = u.modelTime(dt);
    const label sample = sampleIntegrationPoint(STATES_.size());
    forAll(STATES_, i)
    {
        activeIntegrationPoint_ = i;
        if (!solveVmWithinODESolver())
        {
            STATES_[i][u.voltageStateI] = u.prescribedVm(Vm[i]);
        }
        setActiveVmRate(i, u.vmInputScale(), u.timeScale());
        scalar& h = step()[i];
        h = min(h, interval);
        odeSolver().solve(from, to, STATES_[i], h);
        Im[i] = finishPoint(i, to);
        if (i == sample) debugPrintFields(i, from, to, h);
    }
}

}
