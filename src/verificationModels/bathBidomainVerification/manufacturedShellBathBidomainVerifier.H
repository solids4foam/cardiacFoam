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
    manufacturedShellBathBidomainVerifier

Description
    Manufactured bath bidomain verifier on the spherical bath shell.

Author
    Simao Nieto de Castro, UCD.

SourceFiles
    manufacturedShellBathBidomainVerifier.C
\*---------------------------------------------------------------------------*/

#ifndef manufacturedShellBathBidomainVerifier_H
#define manufacturedShellBathBidomainVerifier_H

#include "electroVerificationModel.H"
#include "overrideTypeName.H"
#include "Enum.H"
#include "bathBidomainVerification/manufacturedShellBathBidomainReference.H"

namespace Foam
{

class manufacturedShellBathBidomainVerifier
:
    public electroVerificationModel
{
public:

    //- Data of the outer sphere r3
    enum class outerClosure
    {
        insulated,
        grounded
    };

    static const Enum<outerClosure> outerClosureNames;

private:

    shellBathBidomainMMS::Params p_;
    outerClosure closure_;
    word parameterSet_;
    label nPerDirection_;
    volScalarField* phiEPtr_;
    const labelUList* heartCellMapPtr_;
    mutable bool errorsReported_;
    scalar beta_;
    bool betaInitialised_;

    //- Electrodes: names and positions; those named surface* are the body
    //  surface
    wordList electrodeNames_;
    List<point> electrodePositions_;

    //- Zone of every base cell: the heart cells from the heart cell map, the
    //  bath cells from the cellZones bloodPool and bath
    mutable labelList zones_;

    //- Check the header functions against their self-test samples
    static void selfTest();

    void initialiseBeta(const ionicModel& model);

    //- Zones of the base mesh, checked against the radii of the spheres
    const labelList& zones(const fvMesh& baseMesh) const;

    void validateConfiguration(const ionicModel& model) const;

    //- Check mesh points and boundary faces against the sphere radii, and the
    //  phiE patches against the outer closure
    void validateGeometry(const fvMesh& baseMesh) const;

    //- Gi and Ge on the heart mesh and sigma_b on the bath cells must be the
    //  manufactured ones
    void validateConductivity
    (
        const fvMesh& heartMesh,
        const fvMesh& baseMesh
    ) const;

    //- Exact phiE of the base cells at time t
    tmp<scalarField> exactPhiE(const fvMesh& baseMesh, const scalar t) const;

public:

    OverrideTypeName("manufacturedShellBathBidomainVerifier");

    explicit manufacturedShellBathBidomainVerifier(const dictionary& dict);

    virtual void bindBidomainField(volScalarField& phiE) override;

    virtual void bindBidomainField
    (
        volScalarField& phiE,
        const labelUList& heartCellMap
    ) override;

    virtual void unbindBidomainField() override;

    virtual wordList preProcessFieldNames(const ionicModel& model) const override;

    virtual wordList requiredPostProcessFieldNames
    (const ionicModel& model) const override;

    virtual bool shouldPostProcess
    (const ionicModel& model, const volScalarField& Vm) const override;

    virtual void preProcess
    (
        ionicModel& model,
        volScalarField& Vm,
        PtrList<volScalarField>& fields
    ) override;

    virtual void addManufacturedPdeSource
    (
        volScalarField& sourceField,
        const volTensorField& conductivity,
        const scalar evaluationTime
    ) const override;

    virtual void addManufacturedPhiESource
    (
        volScalarField& rhs,
        const scalar evaluationTime
    ) const override;

    //- The phiE rows read the gradient the bath operator uses
    virtual bool requiresInterfaceGradient() const override
    {
        return true;
    }

    virtual void writeManufacturedFields(const fvMesh& mesh) const override;

    virtual void postProcess
    (
        const ionicModel& model,
        const volScalarField& Vm,
        const PtrList<volScalarField>& fields
    ) override;
};

} // End namespace Foam

#endif

// ************************************************************************* //
