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
    manufacturedPseudoECGVerifier

Description
    Pseudo-ECG manufactured verifier.

Author
    Simao Nieto de Castro, UCD.
\*---------------------------------------------------------------------------*/

#ifndef manufacturedPseudoECGVerifier_H
#define manufacturedPseudoECGVerifier_H

#include "ecgVerificationModel.H"
#include "ecgErrorStatistics.H"
#include "OFstream.H"
#include "Switch.H"
#include "overrideTypeName.H"

namespace Foam
{

class manufacturedPseudoECGVerifier
:
    public ecgVerificationModel
{
    autoPtr<OFstream> outputPtr_;

    Switch enabled_;
    label dimension_;
    Switch anisotropic_;
    word domain_;
    label referenceQuadratureOrder_;
    List<label> checkQuadratureOrders_;

    List<scalar> referenceSpatialValues_;
    List<List<scalar>> checkSpatialValues_;
    tensor cachedConductivity_;
    bool spatialCacheValid_;

    ecgErrorStatistics statistics_;

    bool summaryWritten_;

    void resizeCheckStorage();
    void initialiseOutput();
    void invalidateReferenceCache();
    void rebuildReferenceCache(const tensor& referenceConductivity);

    //- Shell domain: electrodes outside the outer sphere
    void checkShellElectrodes() const;

    //- Shell domain: the conductivity must be G at every cell centre
    void checkShellConductivity(const tensorField& conductivity) const;

    void rebuildShellReferenceCache();

    void updateStatistics
    (
        const List<scalar>& numericValues,
        const List<List<scalar>>& checkReferenceValues,
        const List<scalar>& referenceValues
    );

    void writeSummary();

    manufacturedPseudoECGVerifier(const manufacturedPseudoECGVerifier&);
    void operator=(const manufacturedPseudoECGVerifier&);

public:

    OverrideTypeName("manufacturedPseudoECGVerifier");

    manufacturedPseudoECGVerifier
    (
        const electroStateProvider& stateProvider,
        const word& domainName,
        const dictionary& dict,
        const wordList& electrodeNames,
        const List<vector>& electrodePositions
    );

    virtual ~manufacturedPseudoECGVerifier() = default;

    virtual Requirements requirements() const override;

    //- Read the verifier entry (called by the constructor)
    bool read(const dictionary& dict);

    virtual void record(const List<scalar>& numericValues) override;

    virtual void end() override;
};

} // End namespace Foam

#endif

// ************************************************************************* //
