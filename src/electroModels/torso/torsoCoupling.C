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

#include "torsoCoupling.H"
#include "dictionaryKeyCheck.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

Foam::torsoCoupling::type Foam::torsoCoupling::read
(
    const dictionary& electroProperties
)
{
    const word value
    (
        electroProperties.get<word>("torsoCoupling")
    );

    dictionaryKeyCheck::checkValue
    (
        electroProperties,
        "torsoCoupling",
        value,
        wordList({"none", "bath", "leadField"})
    );

    if (value == "bath")
    {
        return type::bath;
    }

    return value == "leadField" ? type::leadField : type::none;
}


Foam::word Foam::torsoCoupling::name(const type coupling)
{
    switch (coupling)
    {
        case type::bath: return "bath";
        case type::leadField: return "leadField";
        default: return "none";
    }
}


// ************************************************************************* //
