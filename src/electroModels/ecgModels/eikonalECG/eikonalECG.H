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
    eikonalECG

Description
    Template-voltage surrogate ECG solver for eikonal activation-time fields.

Author
    Simao Nieto de Castro, UCD.
\*---------------------------------------------------------------------------*/

#ifndef eikonalECG_H
#define eikonalECG_H

#include "ecgSolver.H"
#include "infiniteMediumLeadField.H"
#include "OFstream.H"
#include "Switch.H"
#include "autoPtr.H"
#include "dictionary.H"
#include "overrideTypeName.H"
#include "volFields.H"
#include "templateSignalProvider.H"

namespace Foam
{

class eikonalECG
:
    public ecgSolver
{
    Switch useManufacturedTemplate_;
    bool manufacturedSineTemplate_;
    scalar manufacturedTemplateDuration_;
    scalar manufacturedTemplateRise_;

    scalar startTime_;
    scalar endTime_;
    scalar deltaT_;

    scalarField lastValues_;
    autoPtr<OFstream> outputPtr_;

    infiniteMediumLeadField leadField_;

    //- Per-cell weight of template i (personalizedTemplates[i], or compiled
    //  tissueTemplates.H curve i selected by region name)
    bool weightsCalculated_;
    autoPtr<templateSignalProvider> templatesPtr_;

    //- Cell gradients of the region weights, index-aligned with them; empty on
    //  the manufactured-template path
    List<vectorField> regionWeightGradients_;

    //- Also evaluate the ECG from fvc::grad of the reconstructed Vm (diagnostic,
    //  off by default)
    Switch checkGradVm_;

    //- See the "personalizedTemplates" sub-dictionary, README.md.
    bool personalizedTemplatesEnabled_;
    bool personalizedTemplatesGenerated_;
    dictionary personalizedTemplatesDict_;

    //- The ionicHeterogeneity the templates are weighted with
    dictionary heterogeneityDict_;
    bool hasHeterogeneity_;

    void calculateTransmuralWeights(const ecgDomain& domain);

    //- Fill regionWeightGradients_ from the region weights (zero-gradient
    //  walls, so no spurious wall gradient).
    void calculateRegionWeightGradients(const fvMesh& mesh);

    //- Reconstructed Vm [V] (diagnostic only).
    void reconstructVm
    (
        scalar sampleTime,
        const volScalarField& activationTime,
        volScalarField& Vm
    ) const;

    void generatePersonalizedTemplates(const ecgDomain& domain);

    //- Analytic grad(Vm) = -sum_k w_k dU_k/ds(t-tau) grad(tau)
    //                      + sum_k U_k(t-tau) grad(w_k)
    void reconstructGradVm
    (
        scalar sampleTime,
        const volScalarField& activationTime,
        const volVectorField& gradActivationTime,
        volVectorField& gradVm
    ) const;

public:

    OverrideTypeName("eikonalECG");

    eikonalECG
    (
        const dictionary& dict,
        const electroDictionaries& dictionaries
    );

    virtual bool writesOwnTimeSeries() const override
    {
        return true;
    }

    //- Requires myocardiumModel eikonal; reconstructs its Vm from the activation
    //  time
    virtual void checkMyocardium
    (
        const myocardiumDomainInterface& myocardium,
        const word& domainName
    ) const override;

    //- Reads the activation time and the conductivity
    virtual void checkState(const ecgDomain& domain) const override;

    virtual void solve
    (
        ecgDomain& domain,
        scalar t0,
        scalar dt,
        scalarField& values
    ) override;
};

} // End namespace Foam

#endif

// ************************************************************************* //
