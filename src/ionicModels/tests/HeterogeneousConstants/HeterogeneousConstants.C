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

#include "HeterogeneousConstantsHarness.H"
void runBuenoOrovio(label, const word&, bool);
void runTNNP(label, const word&, bool);
void runTWorld(label, const word&, bool);
void runToRORd_dynCl(label, const word&, bool);

int main(int argc,char** argv)
{
    argList args(argc,argv);
    #include "createTime.H"
    #include "createMesh.H"
    try
    {
        // A raw upload must invalidate a revision previously recorded by the
        // cached interface, even when the next cached revision is identical.
        batchedIonicCoreCUDA raw;
        raw.allocate(2,1,1,2);
        double first[]={1,2,3,4}, other[]={5,6,7,8}, actual[4];
        require(raw.uploadCellConstants(first,2,2,1),"initial revision not uploaded");
        require(!raw.uploadCellConstants(first,2,2,1),"revision not resident");
        raw.uploadCellConstants(other,2,2);
        require(raw.uploadCellConstants(first,2,2,1),"raw upload did not invalidate revision");
        CARDIAC_CUDA_CHECK(cudaMemcpy(actual,raw.d_cellConstants,sizeof(actual),cudaMemcpyDeviceToHost));
        require(std::memcmp(actual,first,sizeof(actual))==0,"raw/cached upload contents");
        for (const word& method:wordList({"euler","rushLarsen"}))
        for (bool solveVm:{false,true})
        for (label cells:{label(2),mesh.nCells()})
        {
            runBuenoOrovio(cells,method,solveVm);
            runTNNP(cells,method,solveVm);
            runTWorld(cells,method,solveVm);
            runToRORd_dynCl(cells,method,solveVm);

        }
        Info<< "HETEROGENEOUS_PASS cases=48" << endl;
    }
    catch(const std::exception& error)
    {
        std::cerr<<"HETEROGENEOUS_FAIL "<<error.what()<<std::endl;
        return 1;
    }
    return 0;
}
