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

#ifdef USE_PETSC

#include "eikonalSnes.H"

namespace Foam
{

eikonalSnes::eikonalSnes
(
    volScalarField& psi,
    const assembleFunction& assemble
)
:
    psi_(psi),
    assemble_(assemble),
    mesh_(psi.mesh()),
    gi_(psi.mesh().nCells())
{
    makeNbrGid();
}


void eikonalSnes::check(const PetscErrorCode ierr, const char* what)
{
    if (ierr)
    {
        FatalErrorInFunction << "PETSc error " << int(ierr) << " in " << what
            << abort(FatalError);
    }
}


void eikonalSnes::setField(Vec x)
{
    const PetscScalar* xa;
    VecGetArrayRead(x, &xa);
    scalarField& p = psi_.primitiveFieldRef();
    forAll(p, i) p[i] = xa[i];
    VecRestoreArrayRead(x, &xa);
    psi_.correctBoundaryConditions();
}


void eikonalSnes::makeNbrGid()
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


PetscErrorCode eikonalSnes::residual(Vec x, Vec f)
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


PetscErrorCode eikonalSnes::jacobian(Vec x, Mat P)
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


scalar eikonalSnes::residualNorm(Vec x, Vec r)
{
    residual(x, r);
    PetscReal nrm = 0;
    VecNorm(r, NORM_2, &nrm);
    return nrm;
}


int eikonalSnes::solve()
{
    PetscBool init = PETSC_FALSE;
    PetscInitialized(&init);
    if (!init)
    {
        check(PetscInitializeNoArguments(), "PetscInitialize");
    }

    // Keep the defaults and case overrides local to this solve, including
    // options read lazily by the linear solver and preconditioner.
    PetscOptions options;
    check(PetscOptionsCreate(&options), "PetscOptionsCreate");
    check(PetscOptionsPush(options), "PetscOptionsPush");
    PetscOptionsSetValue(nullptr, "-snes_mf_operator", nullptr);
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
    MatDestroy(&P);
    VecDestroy(&x);
    VecDestroy(&r);
    check(PetscOptionsPop(), "PetscOptionsPop");
    check(PetscOptionsDestroy(&options), "PetscOptionsDestroy");
    return int(reason);
}

} // End namespace Foam

#endif // USE_PETSC

// ************************************************************************* //
