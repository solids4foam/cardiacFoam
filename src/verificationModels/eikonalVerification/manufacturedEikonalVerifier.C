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

#include "manufacturedEikonalVerifier.H"

#include "OFstream.H"
#include "OSspecific.H"
#include "PstreamReduceOps.H"
#include "eikonalVerification/manufacturedEikonalReference.H"
#include "addToRunTimeSelectionTable.H"

#include "verificationUtils.H"

namespace Foam
{
using namespace verificationUtils;

defineTypeNameAndDebug(manufacturedEikonalVerifier, 0);

addToRunTimeSelectionTable
(
    eikonalVerificationModel,
    manufacturedEikonalVerifier,
    dictionary
);

manufacturedEikonalVerifier::manufacturedEikonalVerifier
(
    const dictionary& myocardiumDict,
    const dictionary& conductionSystem,
    const fvMesh& mesh,
    const volTensorField& conductivity,
    const dimensionedScalar& chi,
    const dimensionedScalar& Cm,
    const dimensionedScalar& c0,
    const Switch& eikonalAdvectionDiffusionApproach
)
:
    eikonalVerificationModel(myocardiumDict),
    mesh_(mesh),
    conductivity_(conductivity),
    chi_(chi.value()),
    Cm_(Cm.value()),
    c0_(c0.value()),
    writeErrorField_(false),
    dimension_(max(label(1), min(mesh.nGeometricD(), label(3)))),
    k_(manufacturedEikonalK(dimension_)),
    productionPatches_(),
    errorsReported_(false)
{
    const dictionary& cfg = myocardiumDict.subDict("verificationModel");
    writeErrorField_ =
        cfg.lookupOrDefault<Switch>("writeErrorField", false);
    k_ = cfg.lookupOrDefault<vector>("k", k_);
    productionPatches_ =
        cfg.lookupOrDefault<wordRes>("productionPatches", wordRes());

    validateManufacturedEikonalUnitDomain(mesh_, dimension_);
    const vector Mk
    (
        manufacturedEikonalM
        (
            manufacturedEikonalConstantConductivity(conductivity_), chi_, Cm_
        ) & k_
    );

    forAll(mesh_.boundary(), patchI)
    {
        const fvPatch& p = mesh_.boundary()[patchI];
        if (imposesExactValue(p))
        {
            continue;
        }
        scalar maxFlux = 0;
        const vectorField nf(p.nf());
        forAll(nf, faceI)
        {
            maxFlux = max(maxFlux, mag(nf[faceI] & Mk));
        }
        reduce(maxFlux, maxOp<scalar>());
        if (maxFlux > 1e-10*mag(Mk))
        {
            FatalErrorInFunction
                << "productionPatches requires n.(M k) = 0 on patch "
                << p.name() << ": max |n.(M k)| = " << maxFlux
                << ", |M k| = " << mag(Mk) << exit(FatalError);
        }
    }

    Info<< "Enabled manufactured eikonal activation-time verification."
        << endl;
}



tmp<volScalarField> manufacturedEikonalVerifier::sourceTerm() const
{
    const tensor conductivity =
        manufacturedEikonalConstantConductivity(conductivity_);
    const vector& k = k_;

    tmp<volScalarField> tSmms
    (
        new volScalarField
        (
            IOobject
            (
                "Smms",
                mesh_.time().timeName(),
                mesh_,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            mesh_,
            dimensionedScalar("Smms", dimless, 0.0)
        )
    );

    volScalarField& Smms = tSmms.ref();
    const vectorField& centres = mesh_.C().primitiveField();
    scalarField& SmmsValues = Smms.primitiveFieldRef();

    forAll(SmmsValues, cellI)
    {
        SmmsValues[cellI] = manufacturedEikonalSourceTerm
        (
            centres[cellI],
            conductivity,
            chi_,
            Cm_,
            c0_,
            k
        );
    }

    return tSmms;
}


void manufacturedEikonalVerifier::applyConstraints
(
    volScalarField& activationTime
) const
{
    scalar minX = GREAT, minY = GREAT, minZ = GREAT;
    const vectorField& centres = mesh_.C().primitiveField();

    forAll(centres, cellI)
    {
        minX = min(minX, centres[cellI].x());
        minY = min(minY, centres[cellI].y());
        minZ = min(minZ, centres[cellI].z());
    }

    reduce(minX, minOp<scalar>());
    reduce(minY, minOp<scalar>());
    reduce(minZ, minOp<scalar>());

    const vector& k = k_;

    boolList wallCell(centres.size(), false);
    forAll(mesh_.boundary(), patchI)
    {
        if (!imposesExactValue(mesh_.boundary()[patchI]))
        {
            UIndirectList<bool>(wallCell, mesh_.boundary()[patchI].faceCells())
                = true;
        }
    }

    scalarField& activationValues = activationTime.primitiveFieldRef();
    activationValues = -1.0;

    const scalar tolerance = 1e-8;
    forAll(activationValues, cellI)
    {
        const vector& c = centres[cellI];
        bool constrain = false;

        if (dimension_ >= 1 && Foam::mag(c.x() - minX) <= tolerance) constrain = true;
        if (dimension_ >= 2 && Foam::mag(c.y() - minY) <= tolerance) constrain = true;
        if (dimension_ >= 3 && Foam::mag(c.z() - minZ) <= tolerance) constrain = true;

        if (constrain && !wallCell[cellI])
        {
            activationValues[cellI] = manufacturedEikonalTau(c, k);
        }
    }

    volScalarField::Boundary& boundary = activationTime.boundaryFieldRef();
    forAll(boundary, patchI)
    {
        fvPatchScalarField& patchField = boundary[patchI];

        if
        (
            patchField.empty()
         || patchField.type() == "empty"
         || !imposesExactValue(patchField.patch())
        )
        {
            continue;
        }

        const vectorField& faceCentres = patchField.patch().Cf();

        forAll(patchField, faceI)
        {
            patchField[faceI] = manufacturedEikonalTau(faceCentres[faceI], k);
        }
    }

    activationTime.correctBoundaryConditions();
}


void manufacturedEikonalVerifier::postProcess
(
    const volScalarField& activationTime
)
{
    using namespace verificationUtils;

    if (!shouldPostProcess())
    {
        return;
    }

    const vector& k = k_;

    const vectorField& centres = mesh_.C().primitiveField();
    scalarField exact(centres.size(), 0.0);

    forAll(exact, cellI)
    {
        exact[cellI] = manufacturedEikonalTau(centres[cellI], k);
    }

    const auto norms =
        computeNorms(mesh_, activationTime.primitiveField(), exact);

    // Bulk and boundary-adjacent parts of the activation error and of its cell gradient
    vectorField gradExact(centres.size());
    forAll(centres, cellI)
    {
        gradExact[cellI] = manufacturedEikonalGradTau(centres[cellI], k);
    }
    const auto splitRows = bulkBoundaryRows
    (
        mesh_, "activationTime", activationTime.primitiveField(), exact,
        fvc::grad(activationTime)().primitiveField(),
        exactFieldGradient
        (
            mesh_,
            activationTime.name(),
            [&](const point& p) { return manufacturedEikonalTau(p, k); }
        )().primitiveField(),
        gradExact
    );

    // Bulk/boundary split of the activation error, both parts normalised by the
    // total mesh volume, so total^2 = bulk^2 + boundary^2.
    const auto splitNorms =
        computeBoundaryBulkNorms
        (
            mesh_,
            activationTime.primitiveField(),
            exact
        );

    if (writeErrorField_)
    {
        // Written into the current time directory so it sits alongside the
        // mesh-quality volFields produced by `checkMesh -writeAllFields`,
        // letting the local error be correlated against local
        // non-orthogonality and skewness cell by cell. Signed rather than
        // absolute, so that cancellation and one-sided bias remain visible.
        volScalarField activationTimeError
        (
            IOobject
            (
                "activationTimeError",
                mesh_.time().timeName(),
                mesh_,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            mesh_,
            dimensionedScalar("zero", activationTime.dimensions(), 0.0),
            "zeroGradient"
        );

        scalarField& err = activationTimeError.primitiveFieldRef();
        const scalarField& numeric = activationTime.primitiveField();

        forAll(err, cellI)
        {
            err[cellI] = numeric[cellI] - exact[cellI];
        }

        activationTimeError.correctBoundaryConditions();
        activationTimeError.write();

        Info<< "Wrote cellwise activation-time error field "
            << "'activationTimeError' to "
            << mesh_.time().timeName() << endl;
    }

    const fileName outputDir(postProcessingDir(mesh_.time()));
    mkDir(outputDir);
    const fileName outputFile(outputDir/"manufacturedEikonalActivationTime.dat");

    label globalCells = exact.size();
    reduce(globalCells, sumOp<label>());

    if (Pstream::master())
    {
        Info<< nl
            << "Eikonal manufactured activation-time error summary:" << nl
            << "-------------------------------------------------" << nl
            << "Field           L1-error       L2-error       Linf-error" << nl
            << "activationTime  " << norms.first().first() << "   "
            << norms.first().second() << "   " << norms.second() << nl
            << "-------------------------------------------------" << nl
            << "L2 bulk        " << splitNorms.first().first() << nl
            << "L2 boundary    " << splitNorms.first().second() << nl
            << "L2 total       " << splitNorms.second() << nl;
        for (const auto& row : splitRows)
        {
            writeNormRow(Info, row.first(), row.second());
        }
        Info<< "-------------------------------------------------" << endl;

        OFstream os(outputFile);
        os  << "# Eikonal manufactured activation-time summary\n"
            << "Number of cells = " << globalCells << "\n"
            << "# dimension " << dimensionName(dimension_) << "\n"
            << "# chi " << chi_ << "\n"
            << "# Cm " << Cm_ << "\n"
            << "# c0 " << c0_ << "\n"
            << "# k " << k << "\n"
            << "# field L1 L2 Linf\n"
            << "activationTime " << norms.first().first() << " "
            << norms.first().second() << " " << norms.second() << "\n"
            << "# bulk/boundary split of the volume-weighted L2, both parts\n"
            << "# normalised by total mesh volume: total^2 = bulk^2 + bound^2\n"
            << "# field L2bulk L2boundary L2total\n"
            << "activationTimeSplit " << splitNorms.first().first() << " "
            << splitNorms.first().second() << " " << splitNorms.second()
            << "\n";
        os  << "# bulk and boundary-adjacent parts of the activation error and of its\n"
            << "# solved (grad) and exact-field (gradRecon) cell gradients\n"
            << "# field L1 L2 Linf\n";
        for (const auto& row : splitRows)
        {
            writeNormRow(os, row.first(), row.second());
        }
    }

    errorsReported_ = true;
}

} // End namespace Foam

// ************************************************************************* //
