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

#include "eikonalEquation.H"
#include "fvc.H"
#include "fvm.H"
#include "insulatedFaceConductivity.H"
#include "conormalStabilisation.H"
#include "facePeclet.H"

#include <cmath>
#include <limits>

namespace Foam
{

namespace
{

// Fills one field of the metric G = sqrt(Q), Q = g & (M & g), and of the
// direction a = (M & g)/G, given w = M & g.
//
// Q is non-negative for positive-definite M. Evaluated in floating point
// (the matrix-vector product w, then the inner product g & w) it differs from
// the exact value by at most gamma_6 (|g| & (|M| & |g|)), with
// gamma_k = k u/(1 - k u) and u the unit roundoff (Higham, Accuracy and
// Stability of Numerical Algorithms, 2nd ed., Sec. 3.1 and 3.5). A negative Q
// within that bound is rounding of a zero or vanishing Q and is set to zero;
// a negative Q beyond it means M is not positive definite, and a non-finite Q
// means g or M is not finite: both are fatal.
//
// a = w/G where Q > 0 and a = 0 where Q = 0, so a & g = G everywhere. For
// symmetric positive-definite M, |a| = |M^1/2 (M^1/2 g)|/|M^1/2 g|
// <= sqrt(lambda_max(M)).
void evaluateMetric
(
    const vectorField& g,
    const tensorField& M,
    const vectorField& w,
    scalarField& G,
    vectorField& a,
    const word& location,
    const vectorField& centres
)
{
    const scalar u = 0.5*std::numeric_limits<scalar>::epsilon();
    const scalar gamma6 = 6*u/(1 - 6*u);

    forAll(g, i)
    {
        scalar Q = g[i] & w[i];

        if (!std::isfinite(Q))
        {
            FatalErrorInFunction
                << "Non-finite grad(activationTime) & "
                << "(M & grad(activationTime)) = " << Q << " at "
                << location << " " << i << ", centre " << centres[i]
                << ": grad(activationTime) = " << g[i] << ", M = " << M[i]
                << exit(FatalError);
        }

        if (Q < 0)
        {
            const vector magG(cmptMag(g[i]));
            const scalar bound = gamma6*(magG & (cmptMag(M[i]) & magG));

            if (-Q > bound)
            {
                FatalErrorInFunction
                    << "grad(activationTime) & (M & grad(activationTime)) = "
                    << Q << " < -" << bound << " (rounding bound) at "
                    << location << " " << i << ", centre " << centres[i]
                    << ": M = " << M[i] << exit(FatalError);
            }

            Q = 0;
        }

        G[i] = Foam::sqrt(Q);
        a[i] = (Q > 0 ? w[i]/G[i] : vector::zero);
    }
}


void evaluateMetric
(
    const volVectorField& g,
    const volTensorField& M,
    const volVectorField& w,
    volScalarField& G,
    volVectorField& a
)
{
    evaluateMetric
    (
        g.primitiveField(),
        M.primitiveField(),
        w.primitiveField(),
        G.primitiveFieldRef(),
        a.primitiveFieldRef(),
        "cell",
        g.mesh().C().primitiveField()
    );

    forAll(G.boundaryField(), patchI)
    {
        evaluateMetric
        (
            g.boundaryField()[patchI],
            M.boundaryField()[patchI],
            w.boundaryField()[patchI],
            G.boundaryFieldRef()[patchI],
            a.boundaryFieldRef()[patchI],
            "face of patch " + G.mesh().boundary()[patchI].name(),
            G.mesh().C().boundaryField()[patchI]
        );
    }
}

} // End anonymous namespace


eikonalEquation::eikonalEquation
(
    volScalarField& T,
    const volTensorField& M,
    const dimensionedScalar& c0,
    const Switch advection,
    const Switch conormal,
    const Switch sealed
)
:
    T_(T),
    M_(M),
    c0_(c0),
    advection_(advection),
    conormal_(conormal),
    sealed_(sealed),
    gradT_
    (
        IOobject
        (
            "grad(" + T.name() + ")",
            T.mesh().time().timeName(),
            T.mesh(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        T.mesh(),
        dimensionedVector("0", dimTime/dimLength, vector::zero)
    ),
    w_("w", M_ & gradT_),
    G_("G", sqrt(gradT_ & w_)),
    a_
    (
        IOobject
        (
            "a",
            T.mesh().time().timeName(),
            T.mesh(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        T.mesh(),
        dimensionedVector("a", w_.dimensions()/G_.dimensions(), Zero)
    ),
    u_("u", c0_*a_),
    phiU_("phiU", (fvc::interpolate(u_) & T.mesh().Sf())),
    divPhiU_("divPhiU", fvc::div(phiU_)),
    tMf_()
{}


void eikonalEquation::beginStep()
{
    tMf_ = insulatedFaceConductivity(M_, T_, sealed_);
}


tmp<fvScalarMatrix> eikonalEquation::assemble(const volScalarField& S)
{
    const dimensionedScalar one("one", dimless, 1.0);

    gradT_ = fvc::grad(T_);
    w_ = M_ & gradT_;
    evaluateMetric(gradT_, M_, w_, G_, a_);

    if (advection_)
    {
        u_ = c0_*a_;
        phiU_ = (fvc::interpolate(u_) & T_.mesh().Sf());
        divPhiU_ = fvc::div(phiU_);

        // c0 |grad psi|_M = u & grad psi with u lagged; a bounded div
        // scheme keeps the transport monotone
        tmp<fvScalarMatrix> tEqn
        (
            new fvScalarMatrix
            (
               -fvm::laplacian(tMf_(), T_)
              + fvm::div(phiU_, T_)
              + fvm::SuSp(-divPhiU_, T_)
             == one + S
            )
        );

        if (conormal_)
        {
            tEqn.ref() -= conormalStabilisation(tMf_(), T_);
        }

        return tEqn;
    }

    return tmp<fvScalarMatrix>
    (
        new fvScalarMatrix
        (
           -fvm::laplacian(tMf_(), T_)
          + c0_*G_
         == one
          + S
        )
    );
}


void eikonalEquation::solve(fvScalarMatrix& eqn) const
{
    if (advection_)
    {
        eqn.solve("asymmetric_" + T_.name());
    }
    else
    {
        eqn.solve();
    }
}


void eikonalEquation::reportPeclet() const
{
    reportFacePeclet(facePeclet(phiU_, tMf_())(), T_.name());
}

} // End namespace Foam

// ************************************************************************* //
