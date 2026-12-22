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
    conductorLinearSolve

Description
    PETSc solve with the lead-field conductor's operator A = M + C (forward) or
    M + C^T (lead fields).

SourceFiles
    conductorLinearSolve.C

Author
    Simao Nieto de Castro. All rights reserved.
\*---------------------------------------------------------------------------*/

#ifndef conductorLinearSolve_H
#define conductorLinearSolve_H

#include "fvMatricesFwd.H"
#include "volFieldsFwd.H"
#include "dictionary.H"
#include "probedOperator.H"
#include <memory>

namespace Foam
{

class conductorLinearSolve
{
public:

    //- The system solved: A x = b or A^T x = b
    enum class direction { forward, transpose };

    //- How one solve went
    struct record
    {
        //- KSP iterations
        label iterations;

        //- KSP converged reason
        word reason;
    };


private:

    class impl;

    // The solver entry of fvSolution
    const dictionary entry_;

    std::unique_ptr<impl> implPtr_;


public:

    //- Solver for M + C or M + C^T: M the implicit matrix with its pin, psi its
    //  unknown, C the probed explicit part; all must outlive the solver
    conductorLinearSolve
    (
        const word& solverEntry,
        fvScalarMatrix& M,
        const volScalarField& psi,
        const probedOperator& C,
        const direction dir
    );

    conductorLinearSolve(const conductorLinearSolve&) = delete;
    void operator=(const conductorLinearSolve&) = delete;

    ~conductorLinearSolve();


    //- x = A^-1 b (A^-T b for the transpose), from x = 0; fatal unless the
    //  KSP converged
    record solve(const scalarField& b, scalarField& x);

    //- The solver entry of fvSolution
    const dictionary& entry() const
    {
        return entry_;
    }
};

} // End namespace Foam

#endif

// ************************************************************************* //
