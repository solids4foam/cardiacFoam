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

#include "ionicModel.H"
#include "IStringStream.H"
#include <cmath>
#include <sstream>

int main(int argc, char** argv)
{
    using namespace Foam;
    if (argc!=2 && argc!=3) return 2;
    std::ostringstream text;
    text<<"ionicModel TWorldcompactBatched; tissue epicardialCells; batchedBackend "
        <<argv[1]<<"; batchedIntegrator "<<(argc==3 ? argv[2] : "euler")
        <<"; batchedSubsteps 1; solver RKF45;";
    IStringStream input(text.str());
    auto model=ionicModel::New(dictionary(input),1,4e-7,true);
    scalarField vm(1,0),im(1);
    model->solveODE(0,4e-7,vm,im);
    if (!std::isfinite(im[0])) return 3;
    Info<<"BACKEND_SELECTION_PASS backend="<<argv[1]<<endl;
}
