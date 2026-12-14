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
    electrophysicsSystemBuilder

Description
    Builder functions for assembling the electrophysics system components.

Author
    Simao Nieto de Castro. All rights reserved.
\*---------------------------------------------------------------------------*/

#ifndef electrophysicsSystemBuilder_H
#define electrophysicsSystemBuilder_H

#include "electrophysicsSystem.H"
#include "electroDictionaries.H"
#include "electroStateProvider.H"
#include "volFields.H"

namespace Foam
{

class ionicModel;
class electroVerificationModel;

namespace electrophysicsSystemBuilder
{

//- The myocardium of myocardiumProperties and, unless eikonal, ionicProperties
void configureMyocardiumDomain
(
    electrophysicsSystem&       system,
    const fvMesh&               mesh,
    const electroDictionaries&  dictionaries,
    scalar                      initialDeltaT
);

//- The advance scheme of myocardiumProperties
void configureAdvanceScheme
(
    electrophysicsSystem& system,
    const dictionary&     myocardium
);

//- Per entry of conductionSystemProperties: its domain, solver and coupler
void configureConductionDomains
(
    electrophysicsSystem&       system,
    const fvMesh&               mesh,
    const electroDictionaries&  dictionaries,
    scalar                      initialDeltaT
);

//- The bath domain of torsoCoupling bath, from myocardium and torso files
void configureBathPotentialDomain
(
    electrophysicsSystem&       system,
    const fvMesh&               mesh,
    const electroDictionaries&  dictionaries
);

//- The ECG domains of ecgProperties
void configureECGDomains
(
    electrophysicsSystem&       system,
    const myocardiumDomainInterface& myocardium,
    const electroStateProvider* potentialStateProviderPtr,
    const electroDictionaries&  dictionaries
);

} // End namespace electrophysicsSystemBuilder
} // End namespace Foam

#endif

// ************************************************************************* //
