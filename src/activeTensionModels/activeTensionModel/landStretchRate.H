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

#ifndef landStretchRate_H
#define landStretchRate_H

#include "cellOdeModel.H"
#include "dictionary.H"
#include "error.H"
#include "scalar.H"

namespace Foam
{

//- Fibre stretch-rate cap of the tension models, maxLambdaRate in 1/s
inline scalar readMaxLambdaRate(const dictionary& dict, const word& modelName)
{
    const scalar cap = dict.lookupOrDefault<scalar>("maxLambdaRate", 20.0);
    if (cap <= 0.0)
    {
        FatalErrorInFunction
            << modelName << " maxLambdaRate must be positive, got "
            << cap << exit(FatalError);
    }
    return cap;
}

//- Stretch rate within [-cap, cap], in the unit of cap
inline scalar limitStretchRate(const scalar rate, const scalar cap)
{
    return max(min(rate, cap), -cap);
}

//- Stretch rate (1/ms) of a coupled stage, within maxLambdaRate (1/s)
inline scalar limitedStretchRate
(
    const cellSignals& stage,
    const scalar maxLambdaRate
)
{
    return limitStretchRate
    (
        stage[CouplingSignal::STRETCH_RATE], 1e-3*maxLambdaRate
    );
}

}

#endif
