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

#include "ionicNumerics.H"
#include <iostream>
#include <cmath>

int main()
{
    double maxRelative=0;
    for (double z:{1.0,2.0})
    for (double inside:{0.0001,10.0,140.0})
    for (double outside:{0.0001,2.0,150.0})
    for (double x:{-5.0,-0.001,-0.0001,-0.000099999,-1e-8,-1e-16,0.0,
                    1e-16,1e-8,0.000099999,0.0001,0.001,5.0})
    {
        const long double y=x;
        const long double ratio=x==0 ? 1 : y/std::expm1(y);
        const long double expected=z*96485.0L*ratio*
            (inside*std::expm1(y)+(static_cast<long double>(inside)-outside));
        const double actual=Foam::ghkDrivingForce(x/z,96485*x/z,z,96485,inside,outside);
        const double error=std::abs(actual-static_cast<double>(expected));
        const double relative=error/(1+std::abs(static_cast<double>(expected)));
        maxRelative=std::fmax(maxRelative,relative);
        if (!std::isfinite(actual) || relative>2e-12)
        {
            std::cerr<<"GHK_LIMIT_FAIL x="<<x<<" z="<<z<<" relative="<<relative<<'\n';
            return 1;
        }
    }
    std::cout<<"GHK_LIMIT_PASS max_relative="<<maxRelative<<'\n';
}
