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

#ifndef cellModelAssembly_H
#define cellModelAssembly_H

#include "cellPopulation.H"
#include "cellComponent.H"
#include "PtrList.H"

namespace Foam
{
class ElectromechanicalSignalProvider;

namespace cellModelAssembly
{

// One model of a shared cell system. The optional point list maps the
// population index to the model's own point index.
struct mountedModel
{
    cellComponent* model;
    const labelList* points;
};

// Mount the members in one system per point, in the order given. Each
// model must have storage for the population. The caller names the
// signals it prescribes in the inputs at every step and the optional
// exchanges between the models that are switched on; a provider supplies
// any signal still missing. The models, their backing arrays and the
// provider must outlive the population.
autoPtr<cellPopulation> mount
(
    const std::vector<mountedModel>& members, label count, const dictionary& dict,
    couplingSignalSet prescribed = 0, couplingSignalSet exchanges = 0,
    const ElectromechanicalSignalProvider* provider = nullptr
);


}
}
#endif
