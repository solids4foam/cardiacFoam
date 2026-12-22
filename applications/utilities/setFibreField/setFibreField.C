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
    setFibreField

Description
    Set the rule-based fibre field of the Land et al. (2015) ellipsoidal
    ventricle benchmarks.

Author
    Philip Cardiff, UCD.
\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "transform.H"
#include "unitConversion.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    #include "addRegionOption.H"
    #include "setRootCase.H"
    #include "createTime.H"
    #include "createNamedMesh.H"

    Info<< "Reading t" << endl;
    volScalarField t
    (
        IOobject
        (
            "t",
            runTime.timeName(),
            mesh,
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        mesh
    );

    Info<< "Solving the diffusion equation for t" << endl;
    fvScalarMatrix tEqn(fvm::laplacian(t));
    tEqn.solve();
    Info<< "Writing t" << endl;
    t.write();

    const vector k(0, 0, 1);

    volVectorField et("et", fvc::grad(t));
    et /= mag(et);

    volVectorField en("en", k - (k & et)*et);
    en /= mag(en);

    volVectorField el("el", en ^ et);
    el /= mag(el);

    Info<< "Writing et, en, el" << endl;
    et.write();
    en.write();
    el.write();


    const scalar alphaEndo = degToRad(90.0);

    const scalar alphaEpi = degToRad(-90.0);

    const volScalarField alphaRadians
    (
        "alphaRadians",
        alphaEndo*(1.0 - t) + alphaEpi*t
    );
    Info<< "Writing alphaRadians" << endl;
    alphaRadians.write();

    volVectorField f0("f0", el);
    forAll(et, cellI)
    {
        const tensor rotT = Ra(et[cellI], alphaRadians[cellI]);
        f0[cellI] = transform(-rotT, f0[cellI]);
    }
    forAll(et.boundaryField(), patchI)
    {
        forAll(et.boundaryField()[patchI], faceI)
        {
            const tensor rotT = Ra
            (
                et.boundaryField()[patchI][faceI],
                alphaRadians.boundaryField()[patchI][faceI]
            );
            f0.boundaryFieldRef()[patchI][faceI] = transform
            (
                -rotT,
                f0.boundaryField()[patchI][faceI]
            );
        }
    }

    f0.write();


    const surfaceScalarField tf(fvc::interpolate(t));

    surfaceVectorField etf("etf", fvc::interpolate(fvc::grad(t)));
    etf /= mag(etf);

    surfaceVectorField enf("enf", k - (k & etf)*etf);
    enf /= mag(enf);

    surfaceVectorField elf("elf", enf ^ etf);
    elf /= mag(elf);

    etf.write();
    enf.write();
    elf.write();

    const surfaceScalarField alphaRadiansf
    (
        "alphaRadiansf",
        alphaEndo*(1.0 - tf) + alphaEpi*tf
    );
    Info<< "Writing alphaRadiansf" << endl;
    alphaRadiansf.write();

    Info<< "\nEnd\n" << endl;

    return 0;
}


// ************************************************************************* //
