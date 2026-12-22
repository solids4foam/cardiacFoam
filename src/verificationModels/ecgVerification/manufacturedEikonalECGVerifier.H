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
    manufacturedEikonalECGVerifier

Description
    Manufactured verifier for the eikonal template-surrogate ECG.

Author
    Simao Nieto de Castro, UCD.
\*---------------------------------------------------------------------------*/

#ifndef manufacturedEikonalECGVerifier_H
#define manufacturedEikonalECGVerifier_H

#include "ecgVerificationModel.H"
#include "ecgErrorStatistics.H"
#include "OFstream.H"
#include "Switch.H"
#include "overrideTypeName.H"

namespace Foam
{

class manufacturedEikonalECGVerifier
:
    public ecgVerificationModel
{
    autoPtr<OFstream> outputPtr_;

    Switch enabled_;
    label dimension_;
    word domain_;
    label referenceQuadratureOrder_;
    List<label> checkQuadratureOrders_;
    vector k_;
    bool sineTemplate_;
    scalar templateDuration_;
    scalar templateRise_;

    ecgErrorStatistics statistics_;

    bool summaryWritten_;

    //- Shell domain: cached psi and kernel weights per quadrature order
    bool shellCacheValid_;
    List<scalarField> shellPsi_;
    List<List<scalarField>> shellKernel_;

    void resizeStorage();
    void initialiseOutput();
    void updateStatistics
    (
        const List<scalar>& numericValues,
        const List<List<scalar>>& checkReferenceValues,
        const List<scalar>& referenceValues
    );
    void writeSummary();

    //- Shell domain: electrodes outside the outer sphere
    void checkShellElectrodes() const;

    //- Shell domain: check chi, Cm and the conductivity at every cell centre
    void checkShellConfiguration() const;

    void rebuildShellCache();

    //- Shell domain: the check references and the reference at sampleTime
    void shellReferences
    (
        const scalar sampleTime,
        List<List<scalar>>& checkReferenceValues,
        List<scalar>& referenceValues
    ) const;

    const dictionary& manufacturedDict(const dictionary& dict) const;

    manufacturedEikonalECGVerifier
    (
        const manufacturedEikonalECGVerifier&
    ) = delete;
    void operator=(const manufacturedEikonalECGVerifier&) = delete;

public:

    OverrideTypeName("manufacturedEikonalECGVerifier");

    manufacturedEikonalECGVerifier
    (
        const electroStateProvider& stateProvider,
        const word& domainName,
        const dictionary& dict,
        const wordList& electrodeNames,
        const List<vector>& electrodePositions
    );

    virtual ~manufacturedEikonalECGVerifier() = default;

    virtual Requirements requirements() const override;

    //- Read the verifier entry (called by the constructor)
    bool read(const dictionary& dict);

    // Base class override for implicitly timed workflows
    virtual void record(const List<scalar>& numericValues) override;

    //- Record a sample at an explicit time (post-processing pass)

    virtual void record
    (
        scalar sampleTime,
        const List<scalar>& numericValues
    ) override;

    virtual void end() override;
};

} // End namespace Foam

#endif

// ************************************************************************* //
