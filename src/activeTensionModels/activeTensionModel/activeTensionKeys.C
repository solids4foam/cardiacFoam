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

#include "activeTensionKeys.H"
#include "dictionaryKeyCheck.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

const Foam::wordList& Foam::activeTensionKeys::keys()
{
    static const wordList names
    ({
        "activeTensionModel", "constants", "initialStates", "couplingSignal",
        "preconditioningTime", "outputVariables",
        "solver", "absTol", "relTol", "maxSteps",
        "safeScale", "alphaInc", "alphaDec", "minScale", "maxScale",
        "ODESolver",
        "batchedIntegrator", "batchedSubsteps", "batchedParallelCells",
        "batchedParallelMinCells", "storeBatchedAlgebraics"
    });

    return names;
}


void Foam::activeTensionKeys::checkBlocks
(
    const dictionary& activeTensionProperties
)
{
    if
    (
        const dictionary* ovPtr =
            activeTensionProperties.findDict("outputVariables")
    )
    {
        dictionaryKeyCheck::checkKeys
        (
            *ovPtr,
            wordRes({wordRe("export"), wordRe("debug")})
        );
    }
}


void Foam::activeTensionKeys::check
(
    const dictionary& activeTensionProperties
)
{
    wordRes allowed(keys().size() + 1);
    forAll(keys(), i)
    {
        allowed[i] = wordRe(keys()[i]);
    }
    allowed[keys().size()] = wordRe("FoamFile");

    dictionaryKeyCheck::checkKeys(activeTensionProperties, allowed);
    checkBlocks(activeTensionProperties);
}


// ************************************************************************* //
