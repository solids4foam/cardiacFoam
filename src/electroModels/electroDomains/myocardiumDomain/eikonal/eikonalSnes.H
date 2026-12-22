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

Class
    Foam::eikonalSnes

Description
    Newton solve (PETSc SNES) of the steady eikonal advection-diffusion equation.

SourceFiles
    eikonalSnes.C (compiled with USE_PETSC)
\*---------------------------------------------------------------------------*/

#ifndef eikonalSnes_H
#define eikonalSnes_H

#ifdef USE_PETSC

#include <petscsnes.h>
#include <functional>
#include "fvMatrices.H"
#include "volFields.H"
#include "globalIndex.H"
#include "processorFvPatch.H"
#include "OSspecific.H"
#include "CPCCellToCellStencil.H"
#include "HashSet.H"
#include "clockTime.H"
#include <vector>

namespace Foam
{

class eikonalSnes
{
public:

    typedef std::function<tmp<fvScalarMatrix>()> assembleFunction;

private:

    volScalarField& psi_;
    assembleFunction assemble_;
    const fvMesh& mesh_;
    globalIndex gi_;
    labelList start_;
    // Global ids of the neighbour cells across each processor patch
    PtrList<labelList> nbrGid_;
    label nResidual_ = 0;

    //- Jacobian: mf (matrix-free, Picard matrix as preconditioner) | fdcolor
    word jacobianType_;

    static void check(const PetscErrorCode ierr, const char* what);

    void setField(Vec x);

    void makeNbrGid();

public:

    eikonalSnes
    (
        volScalarField& psi,
        const assembleFunction& assemble,
        const dictionary& dict
    );

    //- R(x) = (A(x) x - b(x))/V, held rows included
    PetscErrorCode residual(Vec x, Vec f);

    //- Assembled matrix A(x)/V into P
    PetscErrorCode jacobian(Vec x, Mat P);

    //- Global ids of the cells the residual of each local cell depends on
    List<labelHashSet> jacobianPattern() const;

    //- |R(x)|_2
    scalar residualNorm(Vec x, Vec r);

    //- Newton solve from the current psi; returns the SNES converged reason
    int solve();
};

} // End namespace Foam

#endif // USE_PETSC

#endif
