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
    eikonalSnes.H (header only, compiled with USE_PETSC)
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

    static void check(const PetscErrorCode ierr, const char* what)
    {
        if (ierr)
        {
            FatalErrorInFunction << "PETSc error " << int(ierr) << " in " << what
                << abort(FatalError);
        }
    }

    void setField(Vec x)
    {
        const PetscScalar* xa;
        VecGetArrayRead(x, &xa);
        scalarField& p = psi_.primitiveFieldRef();
        forAll(p, i) p[i] = xa[i];
        VecRestoreArrayRead(x, &xa);
        psi_.correctBoundaryConditions();
    }

    void makeNbrGid()
    {
        volScalarField gid
        (
            IOobject("eikonalSnesGid", mesh_.time().timeName(), mesh_,
                IOobject::NO_READ, IOobject::NO_WRITE, IOobject::NO_REGISTER),
            mesh_, dimensionedScalar(dimless, Zero), "zeroGradient"
        );
        forAll(gid, i) gid[i] = gi_.toGlobal(i);
        gid.correctBoundaryConditions();
        nbrGid_.setSize(mesh_.boundary().size());
        forAll(mesh_.boundary(), pi)
        {
            if (isA<processorFvPatch>(mesh_.boundary()[pi]))
            {
                const scalarField nf(gid.boundaryField()[pi].patchNeighbourField());
                labelList* l = new labelList(nf.size());
                forAll(nf, j) (*l)[j] = label(nf[j] + 0.5);
                nbrGid_.set(pi, l);
            }
            else if (mesh_.boundary()[pi].coupled())
            {
                FatalErrorInFunction << "Coupled patch "
                    << mesh_.boundary()[pi].name() << " of type "
                    << mesh_.boundary()[pi].type()
                    << " is not supported (processor patches only)"
                    << abort(FatalError);
            }
        }
    }

public:

    eikonalSnes
    (
        volScalarField& psi,
        const assembleFunction& assemble,
        const dictionary& dict
    )
    :
        psi_(psi),
        assemble_(assemble),
        mesh_(psi.mesh()),
        gi_(psi.mesh().nCells()),
        jacobianType_(dict.lookupOrDefault<word>("eikonalNewtonJacobian", "mf"))
    {
        Info<< "eikonalSnes: Jacobian " << jacobianType_ << endl;
        makeNbrGid();
    }

    //- R(x) = (A(x) x - b(x))/V, held rows included
    PetscErrorCode residual(Vec x, Vec f)
    {
        setField(x);
        tmp<fvScalarMatrix> teqn(assemble_());
        scalarField R((teqn() & psi_)().primitiveField());
        {
            // fvMatrix::setValues resets the held cells of psi to their
            // values: their residual is diag*(x - value)/V, not zero
            const PetscScalar* xa;
            VecGetArrayRead(x, &xa);
            const scalarField& d = teqn().diag();
            const scalarField& V = mesh_.V();
            forAll(R, i)
            {
                const scalar dx = xa[i] - psi_[i];
                if (dx != 0) R[i] = d[i]*dx/V[i];
            }
            VecRestoreArrayRead(x, &xa);
        }
        PetscScalar* fa;
        VecGetArray(f, &fa);
        forAll(R, i) fa[i] = R[i];
        VecRestoreArray(f, &fa);
        ++nResidual_;
        return 0;
    }

    //- Assembled matrix A(x)/V into P
    PetscErrorCode jacobian(Vec x, Mat P)
    {
        setField(x);
        tmp<fvScalarMatrix> teqn(assemble_());
        const fvScalarMatrix& eqn = teqn();
        const scalarField& V = mesh_.V();
        const label n = mesh_.nCells();
        const label off = gi_.localStart(Pstream::myProcNo());

        MatZeroEntries(P);

        // Diagonal plus the patch internal coefficients (as addBoundaryDiag)
        scalarField diag(eqn.diag());
        forAll(mesh_.boundary(), pi)
        {
            const labelUList& fc = mesh_.boundary()[pi].faceCells();
            const scalarField& ic = eqn.internalCoeffs()[pi];
            forAll(fc, j) diag[fc[j]] += ic[j];
        }
        for (label i = 0; i < n; ++i)
        {
            MatSetValue(P, off + i, off + i, diag[i]/V[i], ADD_VALUES);
        }

        const labelUList& own = mesh_.owner();
        const labelUList& nei = mesh_.neighbour();
        const bool asym = eqn.asymmetric();
        const scalarField& upper = eqn.upper();
        const scalarField& lower = asym ? eqn.lower() : eqn.upper();
        forAll(own, f)
        {
            const label o = own[f], m = nei[f];
            // Row o, column m: upper; row m, column o: lower
            MatSetValue(P, off + o, off + m, upper[f]/V[o], ADD_VALUES);
            MatSetValue(P, off + m, off + o, lower[f]/V[m], ADD_VALUES);
        }

        // Processor patches: A x gets -boundaryCoeffs * x_nbr
        forAll(mesh_.boundary(), pi)
        {
            if (!nbrGid_.set(pi)) continue;
            const labelUList& fc = mesh_.boundary()[pi].faceCells();
            const scalarField& bc = eqn.boundaryCoeffs()[pi];
            const labelList& ng = nbrGid_[pi];
            forAll(fc, j)
            {
                MatSetValue(P, off + fc[j], ng[j], -bc[j]/V[fc[j]], ADD_VALUES);
            }
        }

        MatAssemblyBegin(P, MAT_FINAL_ASSEMBLY);
        MatAssemblyEnd(P, MAT_FINAL_ASSEMBLY);
        return 0;
    }

    //- Global ids (this numbering) of the cells the residual of each local
    //  cell depends on: the CPC stencils of the cell and of its local face
    //  neighbours (velocity and reconstruction use CPC least-squares
    //  gradients). Remote face neighbours contribute their own id only.
    List<labelHashSet> jacobianPattern() const
    {
        const CPCCellToCellStencil cpc(mesh_);
        const globalIndex& gn = cpc.globalNumbering();
        auto toMine = [&](const label g) -> label
        {
            const label proc = gn.whichProcID(g);
            const label l = gn.toLocal(proc, g);
            return l < gi_.localSize(proc) ? gi_.localStart(proc) + l : -1;
        };
        const label n = mesh_.nCells();
        List<labelHashSet> pat(n);
        auto addStencil = [&](labelHashSet& s, const label c)
        {
            for (const label g : cpc[c])
            {
                const label m = toMine(g);
                if (m >= 0) s.insert(m);
            }
        };
        const label off = gi_.localStart(Pstream::myProcNo());
        for (label c = 0; c < n; ++c)
        {
            pat[c].insert(off + c);
            addStencil(pat[c], c);
        }
        forAll(mesh_.owner(), f)
        {
            const label o = mesh_.owner()[f], m = mesh_.neighbour()[f];
            addStencil(pat[o], m);
            addStencil(pat[m], o);
        }
        forAll(mesh_.boundary(), pi)
        {
            if (!nbrGid_.set(pi)) continue;
            const labelUList& fc = mesh_.boundary()[pi].faceCells();
            forAll(fc, j) pat[fc[j]].insert(nbrGid_[pi][j]);
        }
        return pat;
    }

    //- |R(x)|_2
    scalar residualNorm(Vec x, Vec r)
    {
        residual(x, r);
        PetscReal nrm = 0;
        VecNorm(r, NORM_2, &nrm);
        return nrm;
    }

    //- Newton solve from the current psi; returns the SNES converged reason
    int solve()
    {
        PetscBool init = PETSC_FALSE;
        PetscInitialized(&init);
        if (!init)
        {
            check(PetscInitializeNoArguments(), "PetscInitialize");
        }
        if (jacobianType_ != "mf" && jacobianType_ != "fdcolor")
        {
            FatalErrorInFunction << "eikonalNewtonJacobian " << jacobianType_
                << " is not mf or fdcolor" << exit(FatalError);
        }
        // The coloured pattern omits the stencils of face neighbours on other
        // processors, so it is exact in serial only
        if (jacobianType_ == "fdcolor" && Pstream::parRun())
        {
            WarningInFunction
                << "eikonalNewtonJacobian fdcolor is serial only; using mf"
                << endl;
            jacobianType_ = "mf";
        }
        const bool mf = (jacobianType_ == "mf");

        // Keep the defaults and case overrides local to this solve, including
        // options read lazily by the linear solver and preconditioner.
        PetscOptions options;
        check(PetscOptionsCreate(&options), "PetscOptionsCreate");
        check(PetscOptionsPush(options), "PetscOptionsPush");
        if (mf) PetscOptionsSetValue(nullptr, "-snes_mf_operator", nullptr);
        PetscOptionsSetValue(nullptr, "-snes_type", "newtonls");
        PetscOptionsSetValue(nullptr, "-snes_linesearch_type", "bt");
        PetscOptionsSetValue(nullptr, "-snes_monitor", nullptr);
        PetscOptionsSetValue(nullptr, "-snes_converged_reason", nullptr);
        PetscOptionsSetValue(nullptr, "-ksp_type", "gmres");
        PetscOptionsSetValue(nullptr, "-ksp_gmres_restart", "200");
        PetscOptionsSetValue(nullptr, "-ksp_rtol", "1e-6");
        {
            PetscBool hypre = PETSC_FALSE;
            PetscHasExternalPackage("hypre", &hypre);
            if (hypre)
            {
                PetscOptionsSetValue(nullptr, "-pc_type", "hypre");
                PetscOptionsSetValue(nullptr, "-pc_hypre_type", "boomeramg");
            }
            else
            {
                // Without hypre: block Jacobi (ILU per block), ILU in serial
                PetscOptionsSetValue
                (
                    nullptr, "-pc_type", Pstream::parRun() ? "bjacobi" : "ilu"
                );
            }
        }
        // The case's system/, also in parallel (path() is processorN there)
        const fileName optFile(mesh_.time().globalPath()/"system"/"petscOptions.eikonal");
        if (isFile(optFile))
        {
            Info<< "eikonalSnes: PETSc options from " << optFile << endl;
            check
            (
                PetscOptionsInsertFile
                (
                    PETSC_COMM_WORLD, nullptr,
                    optFile.c_str(), PETSC_TRUE
                ),
                "PetscOptionsInsertFile"
            );
        }

        clockTime timer;
        const label n = mesh_.nCells();
        const label N = gi_.totalSize();
        const label off = gi_.localStart(Pstream::myProcNo());

        Vec x, r;
        VecCreateMPI(PETSC_COMM_WORLD, n, N, &x);
        VecDuplicate(x, &r);
        {
            PetscScalar* xa;
            VecGetArray(x, &xa);
            forAll(psi_, i) xa[i] = psi_[i];
            VecRestoreArray(x, &xa);
        }

        Mat P;
        MatFDColoring fdc = nullptr;
        if (mf)
        {
            // Picard matrix: face-neighbour pattern
            labelList dnz(n, 1), onz(n, 0);
            forAll(mesh_.owner(), f)
            {
                ++dnz[mesh_.owner()[f]];
                ++dnz[mesh_.neighbour()[f]];
            }
            forAll(mesh_.boundary(), pi)
            {
                if (!nbrGid_.set(pi)) continue;
                for (const label c : mesh_.boundary()[pi].faceCells()) ++onz[c];
            }
            std::vector<PetscInt> d(dnz.begin(), dnz.end()), o(onz.begin(), onz.end());
            MatCreateAIJ(PETSC_COMM_WORLD, n, n, N, N, 0, d.data(), 0, o.data(), &P);
            MatSetOption(P, MAT_NEW_NONZERO_ALLOCATION_ERR, PETSC_FALSE);
        }
        else
        {
            // Full Jacobian pattern, filled with zeros, then coloured
            const List<labelHashSet> pat(jacobianPattern());
            std::vector<PetscInt> d(n, 0), o(n, 0);
            label nnz = 0;
            forAll(pat, c)
            {
                for (const label g : pat[c])
                {
                    (g >= off && g < off + n) ? ++d[c] : ++o[c];
                }
                nnz += pat[c].size();
            }
            MatCreateAIJ(PETSC_COMM_WORLD, n, n, N, N, 0, d.data(), 0, o.data(), &P);
            forAll(pat, c)
            {
                const labelList cols(pat[c].sortedToc());
                std::vector<PetscInt> cc(cols.begin(), cols.end());
                std::vector<PetscScalar> z(cc.size(), 0.0);
                const PetscInt row = off + c;
                MatSetValues(P, 1, &row, PetscInt(cc.size()), cc.data(), z.data(), INSERT_VALUES);
            }
            MatAssemblyBegin(P, MAT_FINAL_ASSEMBLY);
            MatAssemblyEnd(P, MAT_FINAL_ASSEMBLY);

            MatColoring mc;
            ISColoring isc;
            MatColoringCreate(P, &mc);
            MatColoringSetType(mc, MATCOLORINGSL);
            MatColoringSetFromOptions(mc);
            MatColoringApply(mc, &isc);
            MatColoringDestroy(&mc);
            PetscInt nColors = 0;
            ISColoringGetIS(isc, PETSC_USE_POINTER, &nColors, nullptr);
            ISColoringRestoreIS(isc, PETSC_USE_POINTER, nullptr);
            MatFDColoringCreate(P, isc, &fdc);
            MatFDColoringSetFunction
            (
                fdc,
                // PETSc 3.24 introduced MatFDColoringFn
#if PETSC_VERSION_LT(3, 24, 0)
                reinterpret_cast<PetscErrorCode (*)(void)>
#else
                reinterpret_cast<MatFDColoringFn*>
#endif
                (
                    +[](SNES, Vec xv, Vec fv, void* ctx) -> PetscErrorCode
                    {
                        return static_cast<eikonalSnes*>(ctx)->residual(xv, fv);
                    }
                ),
                this
            );
            MatFDColoringSetFromOptions(fdc);
            MatFDColoringSetUp(P, isc, fdc);
            ISColoringDestroy(&isc);
            Info<< "eikonalSnes: coloured FD Jacobian, "
                << returnReduce(nnz, sumOp<label>()) << " nonzeros, "
                << nColors << " colours" << endl;
        }

        SNES snes;
        SNESCreate(PETSC_COMM_WORLD, &snes);
        SNESSetFunction
        (
            snes, r,
            [](SNES, Vec xv, Vec fv, void* ctx) -> PetscErrorCode
            {
                return static_cast<eikonalSnes*>(ctx)->residual(xv, fv);
            },
            this
        );
        if (mf)
        {
            SNESSetJacobian
            (
                snes, P, P,
                [](SNES, Vec xv, Mat J, Mat Pm, void* ctx) -> PetscErrorCode
                {
                    const PetscErrorCode ierr =
                        static_cast<eikonalSnes*>(ctx)->jacobian(xv, Pm);
                    if (J != Pm)
                    {
                        // Matrix-free operator: sets its base point
                        MatAssemblyBegin(J, MAT_FINAL_ASSEMBLY);
                        MatAssemblyEnd(J, MAT_FINAL_ASSEMBLY);
                    }
                    return ierr;
                },
                this
            );
        }
        else
        {
            SNESSetJacobian(snes, P, P, SNESComputeJacobianDefaultColor, fdc);
        }
        // The round-off floor of |R|_2 grows like sqrt(nCells). Pass the
        // tolerance numerically so small values retain their precision.
        check
        (
            SNESSetTolerances
            (
                snes, 1e-11*Foam::sqrt(scalar(N)), 1e-12, 0, 100, 100000000
            ),
            "SNESSetTolerances"
        );
        check(SNESSetFromOptions(snes), "SNESSetFromOptions");

        nResidual_ = 0;
        check(SNESSolve(snes, nullptr, x), "SNESSolve");

        SNESConvergedReason reason;
        SNESGetConvergedReason(snes, &reason);
        PetscInt its = 0, lits = 0;
        SNESGetIterationNumber(snes, &its);
        SNESGetLinearSolveIterations(snes, &lits);
        const scalar Rend = residualNorm(x, r);
        Info<< "eikonalSnes: reason " << int(reason) << ", Newton iterations "
            << its << ", GMRES iterations " << lits << ", residual evaluations "
            << returnReduce(nResidual_, maxOp<label>()) << ", |R|_2 " << Rend
            << ", solve time " << timer.elapsedTime() << " s" << endl;
        if (reason < 0)
        {
            WarningInFunction
                << "Newton solve did not converge (SNESConvergedReason "
                << int(reason) << "), |R|_2 " << Rend << endl;
        }

        // Leave psi at the SNES solution and every field consistent with it
        setField(x);
        assemble_();

        SNESDestroy(&snes);
        if (fdc) MatFDColoringDestroy(&fdc);
        MatDestroy(&P);
        VecDestroy(&x);
        VecDestroy(&r);
        check(PetscOptionsPop(), "PetscOptionsPop");
        check(PetscOptionsDestroy(&options), "PetscOptionsDestroy");
        return int(reason);
    }
};

} // End namespace Foam

#endif // USE_PETSC

#endif
