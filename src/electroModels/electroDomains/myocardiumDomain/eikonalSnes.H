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
    Newton solve (PETSc SNES) of the steady eikonal advection-diffusion
    equation, after the formResidual / formJacobian design of the solids4foam
    foamPetscSnesHelper.

    The caller supplies one function that assembles the discrete equation at
    the current field (every coefficient, flux and explicit correction rebuilt
    from it, held cells already set). Then
        formResidual: R(x) = (A(x) x - b(x))/V        ('fvMatrix & psi')
        formJacobian: P(x) = A(x)/V, the assembled (Picard) matrix.

    eikonalNewtonJacobian (myocardiumProperties):
        mf       (default) Jacobian-free Newton-Krylov: the Jacobian is applied
                 matrix-free (-snes_mf_operator) by differencing R, and P is
                 only the preconditioner
        fdcolor  (serial only; mf in parallel) the Jacobian is assembled by
                 coloured finite differences of R on the pattern of the
                 cell-point-cell stencils of each cell and of its face
                 neighbours. Exact for gradient schemes whose
                 stencil is within cell-point-cell (Gauss, least squares,
                 sealedWallLeastSquares); fewer Krylov iterations, more
                 residual evaluations

    PETSc options: defaults set in solve() (newtonls with backtracking,
    GMRES(200), hypre BoomerAMG, |R|_2 below 1e-11 sqrt(nCells) or a relative
    reduction of 1e-12), then <case>/system/petscOptions.eikonal if present.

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

    //- Global ids (this numbering) of the cells the residual of each local
    //  cell depends on: the CPC stencils of the cell and of its local face
    //  neighbours (velocity and reconstruction use CPC least-squares
    //  gradients). Remote face neighbours contribute their own id only.
    List<labelHashSet> jacobianPattern() const;

    //- |R(x)|_2
    scalar residualNorm(Vec x, Vec r);

    //- Newton solve from the current psi; returns the SNES converged reason
    int solve();
};

} // End namespace Foam

#endif // USE_PETSC

#endif
