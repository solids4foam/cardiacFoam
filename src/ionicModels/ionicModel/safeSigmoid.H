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

Description
    Exponential forms of the ionic models that cannot overflow exp. At or
    below each overflow point the original expression is evaluated
    unchanged; beyond it the same value is written with exp(-x).

Author
    Simao Nieto de Castro, UCD.
\*---------------------------------------------------------------------------*/

#ifndef safeSigmoid_H
#define safeSigmoid_H

#include "StimulusProtocolPOD.H"

#include <cmath>

//- num/(1 + exp(x))
CARDIAC_HOST_DEVICE inline double divOnePlusExp(const double num, const double x)
{
    if (x > 709.78)
    {
        const double e = std::exp(-x);
        return num*(e/(1.0 + e));
    }
    return num/(1.0 + std::exp(x));
}

//- 1/(1 + exp(x))^2
CARDIAC_HOST_DEVICE inline double invSqOnePlusExp(const double x)
{
    if (x > 354.89)
    {
        const double e = std::exp(-x);
        const double s = e/(1.0 + e);
        return s*s;
    }
    const double y = 1.0 + std::exp(x);
    return 1.0/(y*y);
}

//- num/sqrt(1 + exp(x))
CARDIAC_HOST_DEVICE inline double divSqrtOnePlusExp(const double num, const double x)
{
    if (x > 709.78)
    {
        return num*std::exp(-0.5*x)/std::sqrt(1.0 + std::exp(-x));
    }
    return num/std::sqrt(1.0 + std::exp(x));
}

//- num/(1 + exp(x))^p, p > 0
CARDIAC_HOST_DEVICE inline double divPowOnePlusExp
(
    const double num,
    const double x,
    const double p
)
{
    if (x > 709.78/(p > 1.0 ? p : 1.0))
    {
        return num*std::exp(-p*x)/std::pow(1.0 + std::exp(-x), p);
    }
    return num/std::pow(1.0 + std::exp(x), p);
}

//- num/(c1 exp(a) + c2 exp(b)), 0 < c1, c2 <= 1; the sum overflows from a, b > 709
CARDIAC_HOST_DEVICE inline double divExpSum
(
    const double num,
    const double c1,
    const double a,
    const double c2,
    const double b
)
{
    if (a > 709.0 || b > 709.0)
    {
        const double m = (a > b ? a : b);
        return (num/(c1*std::exp(a - m) + c2*std::exp(b - m)))*std::exp(-m);
    }
    return num/(c1*std::exp(a) + c2*std::exp(b));
}

#endif

// ************************************************************************* //
