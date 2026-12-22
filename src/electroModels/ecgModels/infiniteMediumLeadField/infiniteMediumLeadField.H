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
    infiniteMediumLeadField

Description
    Lead field of an infinite homogeneous extracellular medium, shared by
    pseudoECG and eikonalECG.

SourceFiles
    infiniteMediumLeadField.C

Author
    Simao Nieto de Castro. All rights reserved.
\*---------------------------------------------------------------------------*/

#ifndef infiniteMediumLeadField_H
#define infiniteMediumLeadField_H

#include "dictionary.H"
#include "vectorField.H"
#include "scalarField.H"

namespace Foam
{

class ecgDomain;

class infiniteMediumLeadField
{
    scalar sigmaExtracellular_;
    bool leadVectorsCalculated_;
    List<List<vector>> leadVectors_;

    void calculateLeadVectors(const ecgDomain& domain);

public:

    //- Read sigmaExtracellular from the ECG domain entry dict
    explicit infiniteMediumLeadField(const dictionary& dict);

    //- 1/(4 pi sigma_e)
    scalar scale() const;

    //- Potential at each electrode of domain from the cell gradient of Vm,
    //  summed over all processors
    void evaluate
    (
        const ecgDomain& domain,
        const vectorField& gradVm,
        scalarField& values
    );
};

} // End namespace Foam

#endif

// ************************************************************************* //
