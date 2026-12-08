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
#include "electroDictionaryKeys.H"
#include "dictionaryKeyCheck.H"
#include "Switch.H"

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


void Foam::electroDictionaries::checkDeclared
(
    const word& file,
    const bool declared,
    const string& setting,
    const bool inRegion
) const
{
    const bool exists = io(file, inRegion).typeHeaderOk<IOdictionary>(false);

    if (declared && !exists)
    {
        FatalIOErrorInFunction(root_)
            << "electroProperties sets " << setting.c_str() << " but "
            << path(file, inRegion).c_str() << " does not exist"
            << exit(FatalIOError);
    }

    if (!declared && exists)
    {
        FatalIOErrorInFunction(root_)
            << path(file, inRegion).c_str()
            << " exists but electroProperties sets " << setting.c_str()
            << exit(FatalIOError);
    }
}


void Foam::electroDictionaries::checkAbsent
(
    const word& file,
    const string& note
) const
{
    if (io(file).typeHeaderOk<IOdictionary>(false))
    {
        FatalIOErrorInFunction(root_)
            << path(file).c_str()
            << " exists but electroProperties sets myocardiumSolver "
            << myocardiumSolver_ << ": " << note.c_str()
            << exit(FatalIOError);
    }
}


void Foam::electroDictionaries::checkPresent(const word& file) const
{
    if (!io(file).typeHeaderOk<IOdictionary>(false))
    {
        FatalIOErrorInFunction(root_)
            << "electroProperties sets myocardiumSolver " << myocardiumSolver_
            << ", which reads " << path(file).c_str() << ", but "
            << path(file).c_str() << " does not exist"
            << exit(FatalIOError);
    }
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
            << "does not declare it, or myocardiumSolver "
            << myocardiumSolver_ << " has none." << exit(FatalIOError);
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
    root_(io(electroDictionaryKeys::rootFile)),
    myocardiumSolver_(root_.get<word>("myocardiumSolver")),
    torsoCoupling_(torsoCoupling::type::none),
    myocardiumPtr_(),
    ionicPtr_(),
    conductionSystemPtr_(),
    torsoPtr_(),
    ecgPtr_(),
    activeTensionPtr_(),
    cellModelPtr_()
{
    using namespace electroDictionaryKeys;

    dictionaryKeyCheck::checkValue
    (
        root_, "myocardiumSolver", myocardiumSolver_, myocardiumSolvers()
    );
    checkRoot(root_, myocardiumSolver_, directory_);

    const bool cellModel = integratesCellModel(myocardiumSolver_);
    bool conductionSystem = false;
    bool ecg = false;
    bool activeTension = false;

    if (tissue())
    {
        torsoCoupling_ = torsoCoupling::read(root_);
        conductionSystem = root_.get<Switch>("conductionSystem");
        ecg = root_.get<Switch>("ecg");

        checkDeclared
        (
            conductionSystemFile,
            conductionSystem,
            conductionSystem ? "conductionSystem yes" : "conductionSystem no"
        );
        checkDeclared
        (
            torsoFile,
            torsoCoupling_ != torsoCoupling::type::none,
            "torsoCoupling " + torsoCoupling::name(torsoCoupling_)
        );
        checkDeclared(ecgFile, ecg, ecg ? "ecg yes" : "ecg no");

        if (!cellModel)
        {
            checkAbsent
            (
                ionicFile,
                "eikonalSolver integrates no cell model; its "
                "ionicHeterogeneity is read from myocardiumProperties"
            );
        }

        checkAbsent
        (
            activeTensionFile,
            "activeTensionProperties is read by singleCellSolver, and by "
            "the electromechanics model from the constant directory of "
            "the case"
        );
    }
    else
    {
        activeTension = root_.get<Switch>("activeTension");

        checkDeclared
        (
            activeTensionFile,
            activeTension,
            activeTension ? "activeTension yes" : "activeTension no",
            false
        );

        for (const word& file : {conductionSystemFile, torsoFile, ecgFile})
        {
            checkAbsent
            (
                file,
                "singleCellSolver has no conduction system, torso or ECG"
            );
        }
    }

    checkPresent(myocardiumFile);

    if (cellModel)
    {
        checkPresent(ionicFile);
    }

    myocardiumPtr_ = read(myocardiumFile, true);
    ionicPtr_ = read(ionicFile, cellModel);
    conductionSystemPtr_ = read(conductionSystemFile, conductionSystem);
    torsoPtr_ = read(torsoFile, torsoCoupling_ != torsoCoupling::type::none);
    ecgPtr_ = read(ecgFile, ecg);
    activeTensionPtr_ = read(activeTensionFile, activeTension, false);

    checkMyocardium
    (
        myocardiumPtr_(), myocardiumSolver_, torsoCoupling_, directory_
    );

    if (ionicPtr_)
    {
        checkIonic(ionicPtr_(), directory_);

        cellModelPtr_.reset(new dictionary(ionicPtr_()));

        const dictionary& myocardiumDict = myocardiumPtr_();

        for (const entry& e : myocardiumDict)
        {
            if (cellModelPtr_->found(e.keyword(), keyType::LITERAL))
            {
                FatalIOErrorInFunction(myocardiumPtr_())
                    << "'" << e.keyword() << "' is set in both "
                    << path(myocardiumFile).c_str() << " and "
                    << path(ionicFile).c_str() << "."
                    << exit(FatalIOError);
            }

            cellModelPtr_->add(e);
        }
    }

    if (conductionSystemPtr_)
    {
        checkConductionSystem(conductionSystemPtr_(), directory_);
    }

    if (torsoPtr_)
    {
        checkTorso(torsoPtr_(), directory_);
    }

    if (ecgPtr_)
    {
        checkEcg(ecgPtr_(), directory_);
    }

    if (activeTensionPtr_)
    {
        checkActiveTension(activeTensionPtr_(), directory_);
    }
}


// * * * * * * * * * * * * * * * * Selectors * * * * * * * * * * * * * * * * //

Foam::word Foam::electroDictionaries::readMyocardiumSolver
(
    const Time& runTime,
    const word& region
)
{
    const IOdictionary root
    (
        IOobject
        (
            electroDictionaryKeys::rootFile,
            runTime.caseConstant(),
            region != polyMesh::defaultRegion ? fileName(region) : fileName(),
            runTime,
            IOobject::MUST_READ,
            IOobject::NO_WRITE,
            false
        )
    );

    return root.get<word>("myocardiumSolver");
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

bool Foam::electroDictionaries::tissue() const
{
    return electroDictionaryKeys::tissueSolver(myocardiumSolver_);
}


const Foam::dictionary& Foam::electroDictionaries::ionic() const
{
    return required(ionicPtr_, electroDictionaryKeys::ionicFile);
}


const Foam::dictionary& Foam::electroDictionaries::conductionSystem() const
{
    return required
    (
        conductionSystemPtr_, electroDictionaryKeys::conductionSystemFile
    );
}


const Foam::dictionary& Foam::electroDictionaries::torso() const
{
    return required(torsoPtr_, electroDictionaryKeys::torsoFile);
}


const Foam::dictionary& Foam::electroDictionaries::ecg() const
{
    return required(ecgPtr_, electroDictionaryKeys::ecgFile);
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
