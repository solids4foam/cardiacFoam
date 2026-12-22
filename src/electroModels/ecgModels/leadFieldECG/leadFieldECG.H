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
    leadFieldECG

Description
    ECG of torsoECG from lead fields: phi_e = sum over heart cells of
    z_e V b(Vm) + c_e.

SourceFiles
    leadFieldECG.C

Author
    Simao Nieto de Castro. All rights reserved.
\*---------------------------------------------------------------------------*/

#ifndef leadFieldECG_H
#define leadFieldECG_H

#include "electroStateProvider.H"
#include "leadFieldConductor.H"

namespace Foam
{

class leadFieldECG
{
    //- The electro dictionaries of the case
    const electroDictionaries& dictionaries_;

    const word ecgDomainName_;

    autoPtr<leadFieldConductor> conductorPtr_;

    //- z_e V on the heart cells, per electrode
    List<scalarField> heartWeights_;

    //- Torso cells that carry the shared wall layer of the source
    labelList wallTorsoCells_;

    //- z_e V on wallTorsoCells_, per electrode
    List<scalarField> wallTorsoWeights_;

    //- Constant term c_e, per electrode
    scalarList constants_;

public:

    //- Construct from the electro dictionaries and an ecgProperties entry name
    leadFieldECG
    (
        const electroDictionaries& dictionaries,
        const word& ecgDomainName
    );

    leadFieldECG(const leadFieldECG&) = delete;
    void operator=(const leadFieldECG&) = delete;

    //- Build the conductor on the provider's myocardium, check the signature and
    //  read the electrodes' lead fields
    void load
    (
        const electroStateProvider& provider,
        const wordList& electrodeNames,
        const List<vector>& electrodePositions
    );

    bool loaded() const
    {
        return conductorPtr_.valid();
    }

    const leadFieldConductor& conductor() const
    {
        return conductorPtr_();
    }

    //- Channels sum z_e V b(Vm) + c_e for a heart Vm on the conductor's
    //  heart mesh
    void evaluate(const volScalarField& Vm, scalarField& values) const;
};

} // End namespace Foam

#endif

// ************************************************************************* //
