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
    myocardiumSolver

Description
    Abstract base class for myocardium solvers.

Author
    Simao Nieto de Castro. All rights reserved.
\*---------------------------------------------------------------------------*/

#ifndef myocardiumSolver_H
#define myocardiumSolver_H

#include "pimpleControl.H"
#include "volFields.H"
#include "autoPtr.H"
#include "runTimeSelectionTables.H"
#include "dictionary.H"
#include "fvMesh.H"
#include "fvMeshSubset.H"
#include "electroVolumeFieldDomain.H"
#include "electroVerificationModel.H"

namespace Foam
{

class myocardiumSolver
{
public:

    TypeName("myocardiumSolver");

    declareRunTimeSelectionTable
    (
        autoPtr,
        myocardiumSolver,
        dictionary,
        (
            const fvMesh& mesh,
            const fvMesh& supportMesh,
            const fvMeshSubset* meshSubsetPtr,
            const dictionary& electroProperties,
            const bool externalPhiE
        ),
        (mesh, supportMesh, meshSubsetPtr, electroProperties, externalPhiE)
    );

    //- Construct the kernel solverType from its Coeffs subdictionary.
    //  The caller decides solverType and externalPhiE: true when the bath
    //  domain solves the extracellular potential (torsoCoupling bath), so a
    //  kernel with phiE owns none and reads the bath's.
    static autoPtr<myocardiumSolver> New
    (
        const fvMesh& mesh,
        const fvMesh& supportMesh,
        const fvMeshSubset* meshSubsetPtr,
        const word& solverType,
        const dictionary& coeffs,
        const bool externalPhiE
    );

    virtual ~myocardiumSolver() = default;

    virtual const volScalarField* phiEPtr() const
    {
        return nullptr;
    }

    virtual const volScalarField* phiIPtr() const
    {
        return nullptr;
    }

    virtual const volTensorField* conductivityPtr() const = 0;

    //- True when no current crosses the heart boundary
    virtual bool sealedHeartBoundary() const = 0;

    //- Intracellular and extracellular conductivities of a solver that distinguishes them (bidomain), or null
    virtual const volTensorField* intracellularConductivityPtr() const
    {
        return nullptr;
    }

    virtual const volTensorField* extracellularConductivityPtr() const
    {
        return nullptr;
    }

    virtual const volTensorField& explicitConductivityField() const = 0;

    //- True for a solver with an extracellular potential (bidomain)
    virtual bool hasExtracellularPotential() const
    {
        return false;
    }

    //- The phiE this solver owns and writes, or null. Its owner grants it
    //  to a verification model, which writes the manufactured initial
    //  values into it.
    virtual volScalarField* ownedPhiEPtr()
    {
        return nullptr;
    }

    //- Read heartPhiE, owned and written by a bath domain, in place of an
    //  own phiE; fatal unless the solver supports it
    virtual void bindExternalPhiE(const volScalarField& heartPhiE);

    virtual void unbindExternalPhiE();

    //- Verification model whose manufactured sources the solver adds
    virtual void bindVerifier(const electroVerificationModel* verifier)
    {}

    virtual void solveDiffusionExplicit
    (
        electroVolumeFieldDomain& domain,
        scalar dt
    ) = 0;

    virtual void solveDiffusionImplicit
    (
        electroVolumeFieldDomain& domain,
        scalar dt
    ) = 0;

    //- Standard implicit diffusion advance: the outer PIMPLE loop wraps the
    //  shared non-orthogonal corrector loop over the single-assembly
    //  solveDiffusionImplicit(domain, dt). Kernels normally inherit this and
    //  implement only the 2-arg single assembly.
    virtual void solveDiffusionImplicit
    (
        electroVolumeFieldDomain& domain,
        scalar dt,
        pimpleControl& pimple
    );
};


//- NO_READ on a cellZone sub-mesh, otherwise READ_IF_PRESENT
IOobject::readOption myocardiumFieldReadOption
(
    const fvMeshSubset* meshSubsetPtr
);

//- Gather a sub-mesh field (and its old time) from support-mesh files; false if none
bool readMappedCellField
(
    volScalarField& subField,
    const fvMesh& supportMesh,
    const labelUList& cellMap
);

} // End namespace Foam

#endif

// ************************************************************************* //
