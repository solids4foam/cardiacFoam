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

#include "electroDictionaries.H"
#include "Switch.H"
#include "dictionaryKeyCheck.H"
#include "myocardiumDomainInterface.H"

// * * * * * * * * * * * * * * Static Data Members  * * * * * * * * * * * * * //

const Foam::word Foam::electroDictionaries::rootFile("electroProperties");

const Foam::word Foam::electroDictionaries::myocardiumFile
(
    "myocardiumProperties"
);

const Foam::word Foam::electroDictionaries::ionicFile("ionicProperties");

const Foam::word Foam::electroDictionaries::conductionSystemFile
(
    "conductionSystemProperties"
);

const Foam::word Foam::electroDictionaries::torsoFile("torsoProperties");

const Foam::word Foam::electroDictionaries::ecgFile("ecgProperties");

const Foam::word Foam::electroDictionaries::activeTensionFile
(
    "activeTensionProperties"
);


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

Foam::IOobject Foam::electroDictionaries::io
(
    const word& file,
    const bool inRegion
) const
{
    return IOobject
    (
        file,
        runTime_.caseConstant(),
        inRegion && region_ != polyMesh::defaultRegion
      ? fileName(region_)
      : fileName(),
        runTime_,
        IOobject::MUST_READ,
        IOobject::NO_WRITE,
        false
    );
}


Foam::fileName Foam::electroDictionaries::path
(
    const word& file,
    const bool inRegion
) const
{
    return (inRegion ? directory_ : fileName("constant"))/file;
}


Foam::autoPtr<Foam::IOdictionary> Foam::electroDictionaries::read
(
    const word& file,
    const bool declared,
    const bool inRegion
) const
{
    if (!declared)
    {
        return nullptr;
    }

    return autoPtr<IOdictionary>::New(io(file, inRegion));
}


const Foam::dictionary& Foam::electroDictionaries::required
(
    const autoPtr<IOdictionary>& ptr,
    const word& file
) const
{
    if (!ptr)
    {
        FatalIOErrorInFunction(root_)
            << path(file).c_str() << " is not read: electroProperties "
            << "does not declare it, or the selected model has none."
            << exit(FatalIOError);
    }

    return ptr();
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::electroDictionaries::electroDictionaries
(
    const Time& runTime,
    const word& region
)
:
    runTime_(runTime),
    region_(region),
    directory_
    (
        region == polyMesh::defaultRegion
      ? fileName("constant")
      : fileName("constant")/region
    ),
    root_(io(rootFile)),
    electroModel_(root_.get<word>("electroModel")),
    myocardiumModel_(),
    torsoCoupling_(torsoCoupling::type::none),
    myocardiumPtr_(),
    ionicPtr_(),
    conductionSystemPtr_(),
    torsoPtr_(),
    ecgPtr_(),
    activeTensionPtr_(),
    cellModelPtr_()
{
    dictionaryKeyCheck::checkValue
    (
        root_,
        "electroModel",
        electroModel_,
        wordList({"electrophysiology", "singleCell"})
    );

    bool conductionSystem = false;
    bool ecg = false;
    bool activeTension = false;

    if (tissue())
    {
        torsoCoupling_ = torsoCoupling::read(root_);
        conductionSystem = root_.get<Switch>("conductionSystem");
        ecg = root_.get<Switch>("ecg");

        myocardiumPtr_ = read(myocardiumFile, true);
        myocardiumModel_ = myocardiumPtr_().get<word>("myocardiumModel");

        dictionaryKeyCheck::checkValue
        (
            myocardiumPtr_(),
            "myocardiumModel",
            myocardiumModel_,
            myocardiumDomainInterface::dictionaryConstructorTablePtr_
                ->sortedToc()
        );
    }
    else
    {
        activeTension = root_.get<Switch>("activeTension");
    }

    ionicPtr_ = read(ionicFile, integratesCellModel());
    conductionSystemPtr_ = read(conductionSystemFile, conductionSystem);
    torsoPtr_ = read(torsoFile, torsoCoupling_ != torsoCoupling::type::none);
    ecgPtr_ = read(ecgFile, ecg);
    activeTensionPtr_ = read(activeTensionFile, activeTension, false);

    if (ionicPtr_)
    {
        // An entry of both files keeps its ionicProperties value
        cellModelPtr_.reset(new dictionary(ionicPtr_()));

        const dictionary& owner = tissue() ? myocardiumPtr_() : root_;

        for (const entry& e : owner)
        {
            cellModelPtr_->add(e);
        }
    }
}


// * * * * * * * * * * * * * * * * Selectors * * * * * * * * * * * * * * * * //

Foam::word Foam::electroDictionaries::readElectroModel
(
    const Time& runTime,
    const word& region
)
{
    const IOdictionary root
    (
        IOobject
        (
            rootFile,
            runTime.caseConstant(),
            region != polyMesh::defaultRegion ? fileName(region) : fileName(),
            runTime,
            IOobject::MUST_READ,
            IOobject::NO_WRITE,
            false
        )
    );

    return root.get<word>("electroModel");
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

bool Foam::electroDictionaries::tissue() const
{
    return electroModel_ == "electrophysiology";
}


bool Foam::electroDictionaries::integratesCellModel() const
{
    return myocardiumModel_ != "eikonal";
}


const Foam::dictionary& Foam::electroDictionaries::myocardium() const
{
    return required(myocardiumPtr_, myocardiumFile);
}


const Foam::dictionary& Foam::electroDictionaries::ionic() const
{
    return required(ionicPtr_, ionicFile);
}


const Foam::dictionary& Foam::electroDictionaries::conductionSystem() const
{
    return required
    (
        conductionSystemPtr_, conductionSystemFile
    );
}


const Foam::dictionary& Foam::electroDictionaries::torso() const
{
    return required(torsoPtr_, torsoFile);
}


const Foam::dictionary& Foam::electroDictionaries::ecg() const
{
    return required(ecgPtr_, ecgFile);
}


const Foam::dictionary& Foam::electroDictionaries::ecgEntry
(
    const word& ecgDomainName
) const
{
    return ecg().subDict(ecgDomainName);
}


const Foam::dictionary* Foam::electroDictionaries::heterogeneityDict() const
{
    const dictionary& owner = ionicPtr_ ? ionicPtr_() : myocardiumPtr_();

    return owner.findDict("ionicHeterogeneity");
}


const Foam::dictionary& Foam::electroDictionaries::heterogeneity() const
{
    const dictionary& owner = ionicPtr_ ? ionicPtr_() : myocardiumPtr_();

    return owner.subDict("ionicHeterogeneity");
}


const Foam::dictionary& Foam::electroDictionaries::cellModel() const
{
    (void)ionic();

    return cellModelPtr_();
}


void Foam::electroDictionaries::write()
{
    const auto writeWithDefaults = [](IOdictionary& dict)
    {
        dict.rename(dict.name() + ".withDefaultValues");
        dict.regIOobject::write();
    };

    writeWithDefaults(root_);

    for
    (
        autoPtr<IOdictionary>* ptr :
        {
            &myocardiumPtr_, &ionicPtr_, &conductionSystemPtr_, &torsoPtr_,
            &ecgPtr_, &activeTensionPtr_
        }
    )
    {
        if (*ptr)
        {
            writeWithDefaults(ptr->ref());
        }
    }
}


// ************************************************************************* //
