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

Application
    buildLeadFields

Description
    Adjoint lead fields z = A^-T e of the electrodes of a torsoECG domain with
    torsoCoupling leadField.

Usage
    buildLeadFields [-region <name>] [-ecgDomain <name>]

Author
    Simao Nieto de Castro. All rights reserved.
\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "electroDictionaries.H"
#include "leadFieldConductor.H"
#include "leadFieldAdjoint.H"
#include "conductorLinearSolve.H"
#include "ecgSolver.H"
#include <limits>

using namespace Foam;

namespace
{

// IOobject that is neither read nor written automatically.
IOobject fieldIO
(
    const word& name, const word& instance, const fvMesh& mesh, bool reg
)
{
    return IOobject
    (
        name, instance, mesh, IOobject::NO_READ, IOobject::NO_WRITE, reg
    );
}


// The requested torsoECG entry of ecgProperties, or the only one.
word selectEcgDomain(const dictionary& ecgProperties, const word& requested)
{
    const word torsoType("torsoECG");
    wordList names;
    for (const entry& e : ecgProperties)
    {
        const dictionary* d = e.dictPtr();
        if
        (
            d
         && e.keyword() != "electrodePositions"
         && ecgSolver::selectedType(*d) == torsoType
        )
        {
            names.append(e.keyword());
        }
    }

    if (requested.empty() ? names.size() != 1 : !names.found(requested))
    {
        FatalIOErrorInFunction(ecgProperties)
            << "Need exactly one ecgProperties entry with ecgSolver "
            << "torsoECG, or -ecgDomain naming one of them. Entries: "
            << names << ", -ecgDomain: '" << requested << "'."
            << exit(FatalIOError);
    }

    return requested.empty() ? names[0] : requested;
}


} // End anonymous namespace


int main(int argc, char *argv[])
{
    argList::addNote
    (
        "Write the lead fields of a torsoECG domain with torsoCoupling "
        "leadField."
    );
    #include "addRegionOption.H"
    argList::addOption
    (
        "ecgDomain", "name",
        "torsoECG entry of ecgProperties (default: the only one)"
    );

    #include "setRootCase.H"
    #include "createTime.H"
    #include "createNamedMesh.H"

    IOstream::defaultPrecision(std::numeric_limits<scalar>::max_digits10);

    const electroDictionaries dictionaries(runTime, mesh.name());
    const word ecgDomainName = selectEcgDomain
    (
        dictionaries.ecg(),
        args.getOrDefault<word>("ecgDomain", word::null)
    );

    const leadFieldConductor lfc(mesh, dictionaries, ecgDomainName);
    const passiveConductor& conductor = lfc.conductor();
    const scalar residualTolerance =
        mesh.solverDict("leadField").get<scalar>("residualTolerance");

    volScalarField z(lfc.leadFieldPotential());
    volScalarField heartZ(lfc.heartPotential());

    conductor.fillHeart(z, heartZ);
    tmp<fvScalarMatrix> tM(conductor.assemble(z, heartZ));
    fvScalarMatrix& M = tM.ref();

    const label refCell = conductor.referenceCell();
    const bool pinned = conductor.torso().pinsReference();
    const scalar refDiag = refCell >= 0 ? M.diag()[refCell] : 0;
    conductor.applyReference(M, 0.0);

    const leadFieldAdjoint adjoint(lfc, residualTolerance);
    adjoint.checkSymmetry(M, z);

    conductorLinearSolve solver
    (
        "leadField", M, z, adjoint.C(),
        conductorLinearSolve::direction::transpose
    );
    Info<< "ExecutionTime = " << runTime.elapsedCpuTime() << " s"
        << "  ClockTime = " << runTime.elapsedClockTime() << " s" << nl;

    const wordList& names = lfc.electrodeNames();
    const labelList& cells = lfc.electrodeCells();
    scalarField e(mesh.nCells());
    scalarField zI(mesh.nCells());

    dictionary electrodeRecords;

    forAll(names, electrodeI)
    {
        Info<< "Lead field " << names[electrodeI] << nl;

        e = 0.0;
        if (cells[electrodeI] >= 0)
        {
            e[cells[electrodeI]] = 1.0;
        }

        const conductorLinearSolve::record solved = solver.solve(e, zI);
        z.primitiveFieldRef() = zI;
        z.correctBoundaryConditions();

        Info<< "  " << solved.iterations << " iterations, "
            << solved.reason << nl
            << "ExecutionTime = " << runTime.elapsedCpuTime() << " s"
            << "  ClockTime = " << runTime.elapsedClockTime() << " s" << nl;

        adjoint.checkSolution
        (
            M, z, e, pinned, refCell, refDiag
        );

        const word fieldName("leadField_" + names[electrodeI]);
        volScalarField
        (
            fieldIO(fieldName, runTime.constant(), mesh, false), z
        ).write();

        dictionary record;
        record.add("iterations", solved.iterations);
        record.add("reason", solved.reason);
        record.add("fingerprint", leadFieldConductor::fingerprint(z));
        electrodeRecords.add(names[electrodeI], record);
    }

    {
        dictionary record;
        record.add("leadField", solver.entry());
        record.add("electrodes", electrodeRecords);

        IOdictionary
        (
            fieldIO("leadFieldBuildRecord", runTime.constant(), mesh, false),
            record
        ).regIOobject::writeObject
        (
            IOstreamOption(IOstreamOption::ASCII),
            true
        );
    }

    IOdictionary
    (
        fieldIO("leadFieldSignature", runTime.constant(), mesh, false),
        lfc.signature()
    ).regIOobject::write();

    Info<< "End" << nl << endl;

    return 0;
}


// ************************************************************************* //
