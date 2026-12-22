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
    manufacturedShellLeadFieldECGVerifier

Description
    Lead-field ECG verifier on the spherical shell.

SourceFiles
    manufacturedShellLeadFieldECGVerifier.C

Author
    Simao Nieto de Castro. All rights reserved.
\*---------------------------------------------------------------------------*/

#ifndef manufacturedShellLeadFieldECGVerifier_H
#define manufacturedShellLeadFieldECGVerifier_H

#include "leadFieldECGVerifierBase.H"
#include "ecgVerification/manufacturedShellLeadFieldECGReference.H"
#include "bathBidomainVerification/manufacturedShellBathBidomainReference.H"
#include "Enum.H"
#include "PtrList.H"
#include "overrideTypeName.H"

namespace Foam
{

class manufacturedShellLeadFieldECGVerifier
:
    public leadFieldECGVerifierBase
{
public:

    //- The solution the verifier compares with
    enum class solutionType
    {
        transmission,
        bathShell
    };

    static const Enum<solutionType> solutionTypeNames;

private:

    solutionType solution_;

    //- The parameters of the solutions
    shellTransmissionMMS::Params shellParams_;
    shellBathBidomainMMS::Params bathParams_;

    //- The functions of the selected solution
    label refZoneOf(const point& p) const;
    scalar refSigmaB(const point& p, const label zone) const;
    symmTensor refGi(const point& p) const;
    symmTensor refGe(const point& p) const;
    scalar refPhiESource(const point& p, const scalar t, const label zone) const;
    vector refGradPhiE(const point& p, const scalar t, const label zone) const;

    //- The lead fields z_e
    PtrList<volScalarField> leadFields_;

    //- The solution zone of every base cell (its cellZone)
    labelList shellZones_;

    //- phiE source and outer-boundary current at t as one source,
    //  volume mean removed
    tmp<volScalarField> shellSource
    (
        const scalar t,
        const dimensionSet& dims
    ) const;


    // Reference hooks

        virtual word referenceName() const override;

        //- Check the conductor against the solution and read the lead
        //  fields
        virtual void initialiseReference
        (
            const leadFieldConductor& lfc
        ) override;

        virtual scalar exactVm
        (
            const point& p,
            const scalar t
        ) const override;

        //- The formula of zone, or of the zone containing p when zone < 0
        virtual scalar referencePhi
        (
            const point& p,
            const scalar t,
            const label zone
        ) const override;

        virtual label cellZone(const label cellI) const override
        {
            return shellZones_[cellI];
        }

        virtual tmp<volScalarField> staticSource
        (
            const volScalarField& VmExact,
            const scalar t,
            scalarField& leadFieldStatic
        ) const override;


public:

    OverrideTypeName("manufacturedShellLeadFieldECGVerifier");

    manufacturedShellLeadFieldECGVerifier
    (
        const electroStateProvider& stateProvider,
        const word& domainName,
        const dictionary& dict,
        const wordList& electrodeNames,
        const List<vector>& electrodePositions
    );

    virtual ~manufacturedShellLeadFieldECGVerifier() = default;

    //- Read the verifier entry (called by the constructor)
    bool read(const dictionary& dict);

    //- Write Gi, Ge and the torso conductivity of the solution on the
    //  undecomposed mesh
    virtual void writeManufacturedFields(const fvMesh& mesh) const override;
};

} // End namespace Foam

#endif

// ************************************************************************* //
