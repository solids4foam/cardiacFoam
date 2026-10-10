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
#include <cstdlib>
#include <sstream>

int main(int argc, char** argv)
{
    using namespace Foam;
    if (argc!=2 && argc!=3) return 2;
    std::ostringstream text;
    const char* requestedModel=std::getenv("IONIC_BACKEND_MODEL");
    const word modelName=requestedModel ? requestedModel : "TWorldcompactBatched";
    const bool nativeTissues=modelName=="BuenoOroviocompactBatched"
        || modelName=="TNNPcompactBatched" || modelName=="TWorldcompactBatched"
        || modelName=="ToRORd_dynClcompactBatched";
    text<<"ionicModel "<<modelName
        <<"; tissue "<<(nativeTissues ? "epicardialCells" : "myocyte")
        <<"; dimension \"2D\"; sex neutral; batchedBackend "
        <<argv[1]<<"; batchedIntegrator "<<(argc==3 ? argv[2] : "euler")
        <<"; batchedSubsteps 1; solver RKF45;";
    IStringStream input(text.str());
    auto model=ionicModel::New(dictionary(input),1,4e-7,true);
    if (std::getenv("IONIC_TEST_GRADIENT"))
    {
        const wordList names=model->constantVariableNames();
        IStringStream gradientInput("beta 0; scalingMin 0.9; scalingMax 1.1; variables ("
            +names[0]+");");
        model->configureGradientAxisHeterogeneity(scalarField(1,0.5),dictionary(gradientInput));
        Info<<"GRADIENT_CONFIGURATION_ACCEPTED"<<endl;
    }
    scalarField vm(1,0),im(1);
    model->solveODE(0,4e-7,vm,im);
    if (!std::isfinite(im[0])) return 3;
    Info<<"BACKEND_SELECTION_PASS backend="<<argv[1]<<endl;
}
