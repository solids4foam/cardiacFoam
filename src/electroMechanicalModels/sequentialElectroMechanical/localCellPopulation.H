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

#ifndef localCellPopulation_H
#define localCellPopulation_H

#include "cellModelAssembly.H"
#include "ionicModel.H"
#include "activeTensionModel.H"

namespace Foam
{
namespace electroMechanicalModels
{

// Eikonal pacing and mechanical history live outside the local ODE.
class localCellPopulation
{
    const volScalarField& activation_;
    autoPtr<ionicModel> ionic_;
    PtrList<cellIntegrationGroup> batches_;
    const word checkpointName_;
    scalarField previous_;
    autoPtr<volScalarField> calcium_;

    IOobject checkpoint(IOobject::readOption) const;
    label stride() const;
    void publish(label, scalar, const cellOdeCoupling&, scalarField&);

public:
    localCellPopulation
    (
        const fvMesh&, const dictionary&, activeTensionModel&
    );
    void readRestartState(scalarField&);
    void writeRestartState() const;
    void advance(scalar, scalar, const scalarField&, scalarField&);
};

}
}
#endif
