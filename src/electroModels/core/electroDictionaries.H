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
    Foam::electroDictionaries

Description
    The electro dictionaries of a case, read from the constant directory of
    the electro mesh: constant/ or constant/<region>/.

        electroProperties            always: myocardiumSolver and the
                                     declaration of the optional files
        myocardiumProperties         always
        ionicProperties              singleCellSolver, monodomainSolver,
                                     bidomainSolver
        conductionSystemProperties   conductionSystem yes
        torsoProperties              torsoCoupling bath | leadField
        ecgProperties                ecg yes
        activeTensionProperties      activeTension yes (singleCellSolver),
                                     in the constant directory of the case

    electroProperties of a tissue solver holds myocardiumSolver,
    torsoCoupling, conductionSystem and ecg; that of singleCellSolver holds
    myocardiumSolver and activeTension. Every key is required. A declared
    file that does not exist and a file that exists without being declared
    are fatal. Each file is checked against its table
    (electroDictionaryKeys).

    Domains and models are handed these dictionaries and open no file.

SourceFiles
    electroDictionaries.C
\*---------------------------------------------------------------------------*/

#ifndef electroDictionaries_H
#define electroDictionaries_H

#include "IOdictionary.H"
#include "Time.H"
#include "polyMesh.H"
#include "autoPtr.H"
#include "torsoCoupling.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                     Class electroDictionaries Declaration
\*---------------------------------------------------------------------------*/

class electroDictionaries
{
    // Private data

        const Time& runTime_;

        //- Region of the electro mesh
        const word region_;

        //- Directory of the electro dictionaries, relative to the case
        const fileName directory_;

        //- electroProperties
        IOdictionary root_;

        word myocardiumSolver_;

        torsoCoupling::type torsoCoupling_;

        autoPtr<IOdictionary> myocardiumPtr_;
        autoPtr<IOdictionary> ionicPtr_;
        autoPtr<IOdictionary> conductionSystemPtr_;
        autoPtr<IOdictionary> torsoPtr_;
        autoPtr<IOdictionary> ecgPtr_;
        autoPtr<IOdictionary> activeTensionPtr_;

        //- ionicProperties with the entries of myocardiumProperties
        autoPtr<dictionary> cellModelPtr_;


    // Private Member Functions

        //- IOobject of a file of the electro mesh, or of the case when
        //  inRegion is false; not registered
        IOobject io(const word& file, const bool inRegion = true) const;

        //- Path of a file relative to the case, for messages
        fileName path(const word& file, const bool inRegion = true) const;

        //- Fatal unless file exists exactly when declared; setting is the
        //  electroProperties entry that declares it, e.g. "ecg yes"
        void checkDeclared
        (
            const word& file,
            const bool declared,
            const string& setting,
            const bool inRegion = true
        ) const;

        //- Fatal if file exists: note says why the solver has none
        void checkAbsent(const word& file, const string& note) const;

        //- Fatal unless file, which myocardiumSolver reads, exists
        void checkPresent(const word& file) const;

        //- Read file when declared
        autoPtr<IOdictionary> read
        (
            const word& file,
            const bool declared,
            const bool inRegion = true
        ) const;

        //- The dictionary of ptr, fatal when file was not read
        const dictionary& required
        (
            const autoPtr<IOdictionary>& ptr,
            const word& file
        ) const;

        electroDictionaries(const electroDictionaries&) = delete;
        void operator=(const electroDictionaries&) = delete;


public:

    // Constructors

        //- Read and check the dictionaries of the electro mesh region
        explicit electroDictionaries
        (
            const Time& runTime,
            const word& region = polyMesh::defaultRegion
        );


    // Selectors

        //- The myocardiumSolver of electroProperties, read alone
        static word readMyocardiumSolver
        (
            const Time& runTime,
            const word& region = polyMesh::defaultRegion
        );


    // Member Functions

        //- Directory of the electro dictionaries, relative to the case
        const fileName& directory() const
        {
            return directory_;
        }

        //- Path of an electro dictionary relative to the case, for messages
        fileName relativePath(const word& file) const
        {
            return directory_/file;
        }

        const word& myocardiumSolver() const
        {
            return myocardiumSolver_;
        }

        //- True for monodomainSolver, bidomainSolver and eikonalSolver
        bool tissue() const;

        //- none for singleCellSolver
        torsoCoupling::type torsoCoupling() const
        {
            return torsoCoupling_;
        }

        //- electroProperties
        const dictionary& root() const
        {
            return root_;
        }

        //- myocardiumProperties
        const dictionary& myocardium() const
        {
            return myocardiumPtr_();
        }

        //- ionicProperties, or nullptr for eikonalSolver
        const dictionary* ionicPtr() const
        {
            return ionicPtr_.get();
        }

        //- ionicProperties; fatal for eikonalSolver
        const dictionary& ionic() const;

        //- conductionSystemProperties, or nullptr with conductionSystem no
        const dictionary* conductionSystemPtr() const
        {
            return conductionSystemPtr_.get();
        }

        //- conductionSystemProperties; fatal with conductionSystem no
        const dictionary& conductionSystem() const;

        //- torsoProperties, or nullptr with torsoCoupling none
        const dictionary* torsoPtr() const
        {
            return torsoPtr_.get();
        }

        //- torsoProperties; fatal with torsoCoupling none
        const dictionary& torso() const;

        //- ecgProperties, or nullptr with ecg no
        const dictionary* ecgPtr() const
        {
            return ecgPtr_.get();
        }

        //- ecgProperties; fatal with ecg no
        const dictionary& ecg() const;

        //- The entry of an ECG domain in ecgProperties
        const dictionary& ecgEntry(const word& ecgDomainName) const;

        //- activeTensionProperties of singleCellSolver, or nullptr with
        //  activeTension no and for a tissue solver
        const dictionary* activeTensionPtr() const
        {
            return activeTensionPtr_.get();
        }

        //- The ionicHeterogeneity that weights templates: that of
        //  ionicProperties, or of myocardiumProperties for eikonalSolver;
        //  nullptr when there is none
        const dictionary* heterogeneityDict() const;

        //- The dictionary the cell model of the myocardium, its verifier and
        //  pre-pacing are built from: ionicProperties with the entries of
        //  myocardiumProperties; fatal for eikonalSolver
        const dictionary& cellModel() const;

        //- Write each file read as <file>.withDefaultValues
        void write();
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
