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
    Foam::electrophysiologyModel

Description
    The "electrophysiology" electroModel: a myocardium-centred system of domains
    built by electrophysicsSystemBuilder.

Author
    Simao Nieto de Castro, UCD.

SourceFiles
    electrophysiologyModel.C
\*---------------------------------------------------------------------------*/

#ifndef electrophysiologyModel_H
#define electrophysiologyModel_H

#include "electroModel.H"
#include "ionicModel.H"
#include "electroVerificationModel.H"
#include "overrideTypeName.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                   Class electrophysiologyModel Declaration
\*---------------------------------------------------------------------------*/

class electrophysiologyModel
:
    public electroModel
{
    //- Disallow copy
    electrophysiologyModel(const electrophysiologyModel&) = delete;
    void operator=(const electrophysiologyModel&) = delete;


public:

    //- Runtime type information
    OverrideTypeName("electrophysiologyModel");

    // Constructors

        //- Construct as selected by electroModel::New, then build the full
        //  domain system
        electrophysiologyModel
        (
            const word& modelType,
            Time& runTime,
            const word& region = dynamicFvMesh::defaultRegion
        );

        virtual void setDeltaT(Time& runTime) override;

        virtual void writeRestartState() const override;

    //- Destructor
    virtual ~electrophysiologyModel() = default;
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
