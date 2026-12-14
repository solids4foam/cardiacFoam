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
#include "ionicTemplates.H"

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

    //- Index-aligned: regionWeights_[i] is the per-cell weight for
    //  personalizedTemplates_[i] (personalized path) or for the i'th of
    //  the 3 fixed compiled tissueTemplates.H curves, in
    //  [endo, mid, epi] order (compiled/no-personalization path). Sized
    //  and populated by generatePersonalizedTemplates() or
    //  calculateTransmuralWeights().
    bool weightsCalculated_;
    List<scalarField> regionWeights_;

    //- Cell gradients of regionWeights_, index-aligned with it. With
    //  Vm = sum_k w_k U_k(t - tau), grad(Vm) has a second product-rule
    //  term, sum_k U_k(t - tau) grad(w_k), which carries the voltage
    //  difference between templates (e.g. transmural repolarisation
    //  heterogeneity). Computed once, after the weights. Empty on the
    //  manufactured-template path, which uses one template.
    List<vectorField> regionWeightGradients_;

    //- Compiled-template path only: which of the 3 compiled curves
    //  [endo, mid, epi] region i uses, matched by region name
    //  (endocardialCells, mCells, epicardialCells), so any subset of
    //  regions (e.g. endocardial and epicardial only) selects the right
    //  curves.
    labelList compiledCurveIndex_;

    //- Optional diagnostic: also evaluate the ECG from fvc::grad of the
    //  reconstructed Vm and report the largest difference from the
    //  product-rule ECG. Off by default.
    Switch checkGradVm_;

    //- See the "personalizedTemplates" sub-dictionary, README.md.
    bool personalizedTemplatesEnabled_;
    bool personalizedTemplatesGenerated_;
    dictionary personalizedTemplatesDict_;
    List<ionicTemplates::DynamicTemplate> personalizedTemplates_;

    //- The ionicHeterogeneity the templates are weighted with
    dictionary heterogeneityDict_;
    bool hasHeterogeneity_;

    void calculateTransmuralWeights(const ecgDomain& domain);

    //- Fill regionWeightGradients_ from regionWeights_ (zero-gradient
    //  walls, so no spurious wall gradient).
    void calculateRegionWeightGradients(const fvMesh& mesh);

    //- Template i value [V] and slope [V/s] at local time s, for the
    //  personalized or compiled template set.
    void evaluateRegionTemplate
    (
        label regionI,
        scalar localTime,
        scalar& value,
        scalar& slope
    ) const;

    //- Reconstructed Vm [V] (diagnostic only).
    void reconstructVm
    (
        scalar sampleTime,
        const volScalarField& activationTime,
        volScalarField& Vm
    ) const;

    void generatePersonalizedTemplates(const ecgDomain& domain);

    //- Analytic grad(Vm) = -sum_k w_k dU_k/ds(t-tau) grad(tau)
    //                      + sum_k U_k(t-tau) grad(w_k),
    //  reusing tau's own gradient
    //  instead of numerically re-differentiating the reconstructed Vm field.
    //  Differentiating U(t-tau) via a mesh stencil applied to its sampled
    //  values loses an order of accuracy relative to this chain rule, because
    //  it re-derives a gradient from an already nonlinear-transformed field
    //  rather than reusing tau's own smooth, well-resolved gradient.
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

    //- Requires an activation-time myocardium (myocardiumModel eikonal), whose Vm it
    //  reconstructs from the activation time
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
