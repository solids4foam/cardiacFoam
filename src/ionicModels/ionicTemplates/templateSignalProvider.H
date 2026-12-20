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
    Foam::templateSignalProvider

Description
    Vm and Cai of each cell from its region templates, as the weighted sum
    over regions of the piecewise-linear template curve at the time since the
    cell's activation, and the slope of that sum. This is the one evaluator of
    activation time to template value. A cell with activationTime < 0 stays at
    the template's first sample.

SourceFiles
    templateSignalProvider.C

Author
    Simao Nieto de Castro, UCD.
\*---------------------------------------------------------------------------*/

#ifndef templateSignalProvider_H
#define templateSignalProvider_H

#include "electromechanicalSignalProvider.H"
#include "ionicTemplates.H"
#include "volFields.H"

namespace Foam
{

class templateSignalProvider
:
    public ElectromechanicalSignalProvider
{
    const scalarField* activationTime_;
    const scalar* clock_;
    List<ionicTemplates::DynamicTemplate> templates_;
    List<scalarField> weights_;

    const scalarField& series
    (
        const label r,
        const CouplingSignal s
    ) const
    {
        return
            s == CouplingSignal::CAI ? templates_[r].valuesCai
          : templates_[r].valuesMv;
    }

    scalar localTime(const label i) const;

public:

    //- Construct from the mesh holding activationTime, a
    //  personalizedTemplates dictionary and the ionicHeterogeneity
    //  dictionary whose regions the templates are weighted with, nullptr
    //  when the templates select their cells with ionicModels blocks
    templateSignalProvider
    (
        const fvMesh& mesh,
        const dictionary& templatesDict,
        const dictionary* heterogeneityDictPtr
    );

    //- Construct from templates and their per-cell weights. signal()
    //  needs the activation time of each cell and the time they are
    //  evaluated at, both held by reference; without them only the
    //  explicit-time functions are available
    templateSignalProvider
    (
        const List<ionicTemplates::DynamicTemplate>& templates,
        const List<scalarField>& weights,
        const scalarField* activationTime = nullptr,
        const scalar* clock = nullptr
    );

    virtual ~templateSignalProvider() = default;

    //- Linear interpolation of values on times, clamped to the end values;
    //  0 for fewer than two samples
    static scalar interpolate
    (
        scalar localTime,
        const scalar* times,
        const scalar* values,
        label numSamples
    );

    //- Slope of interpolate(): the secant between the bracketing samples,
    //  0 outside the table
    static scalar interpolateSlope
    (
        scalar localTime,
        const scalar* times,
        const scalar* values,
        label numSamples
    );

    label nRegions() const
    {
        return templates_.size();
    }

    const scalarField& weights(const label r) const
    {
        return weights_[r];
    }

    virtual bool hasSignal(const CouplingSignal s) const override
    {
        return
            s == CouplingSignal::VM
         || (s == CouplingSignal::CAI && !templates_[0].valuesCai.empty());
    }

    //- Signal s of region r, and its time derivative, at the time since
    //  activation
    scalar regionValue
    (
        const label r,
        const CouplingSignal s,
        const scalar localTime
    ) const;

    scalar regionSlope
    (
        const label r,
        const CouplingSignal s,
        const scalar localTime
    ) const;

    //- Signal s of cell i, and its time derivative, at the time since
    //  activation: the sum over regions weighted with the cell's weights
    scalar value
    (
        const label i,
        const CouplingSignal s,
        const scalar localTime
    ) const;

    scalar slope
    (
        const label i,
        const CouplingSignal s,
        const scalar localTime
    ) const;

    virtual scalar signal(const label i, const CouplingSignal s) const override;
};

} // End namespace Foam

#endif

// ************************************************************************* //
