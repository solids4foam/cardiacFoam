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

\*---------------------------------------------------------------------------*/

#include "electroDomainCoupler.H"
#include "addToRunTimeSelectionTable.H"

namespace Foam
{

defineTypeNameAndDebug(electroDomainCoupler, 0);
defineRunTimeSelectionTable(electroDomainCoupler, dictionary);


autoPtr<electroDomainCoupler> electroDomainCoupler::New
(
    tissueCouplingEndpoint& primaryDomain,
    electroDomainInterface&       secondaryDomain,
    const dictionary&         dict
)
{
    const word modelType
    (
        dict.lookupOrDefault<word>("electroDomainCoupler", word::null)
    );

    if (modelType.empty())
    {
        FatalErrorInFunction
            << "No electro-domain coupling model specified in the coupling "
            << "sub-dictionary of '" << dict.parent().dictName() << "'." << nl
            << "Expected key electroDomainCoupler."
            << exit(FatalError);
    }

    Info<< "Selecting electroDomainCoupler " << modelType << nl;

    auto* ctorPtr = dictionaryConstructorTable(modelType);

    if (!ctorPtr)
    {
        FatalErrorInFunction
            << "Unknown electroDomainCoupler type " << modelType << nl
            << "Valid types:" << nl
            << dictionaryConstructorTablePtr_->sortedToc()
            << exit(FatalError);
    }

    autoPtr<electroDomainCoupler> coupler
    (
        ctorPtr(primaryDomain, secondaryDomain, dict)
    );

    if (dict.found("verificationModel"))
    {
        coupler->verificationModelPtr_ = couplingVerificationModel::New
        (
            dict.subDict("verificationModel")
        );
    }

    return coupler;
}

} // End namespace Foam

// ************************************************************************* //
