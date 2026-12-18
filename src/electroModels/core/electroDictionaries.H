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

        electroProperties            always: electroModel and the
                                     declaration of the optional files
        myocardiumProperties         electroModel electrophysiology; its
                                     first entry is myocardiumModel
        ionicProperties              electroModel singleCell, and
                                     myocardiumModel monodomain | bidomain
        conductionSystemProperties   conductionSystem yes
        torsoProperties              torsoCoupling bath | leadField
        ecgProperties                ecg yes
        activeTensionProperties      activeTension yes (singleCell), in the
                                     constant directory of the case

    electroProperties of electroModel electrophysiology holds electroModel,
    torsoCoupling, conductionSystem and ecg; that of electroModel singleCell
    holds electroModel, activeTension and the pacing protocol. A declared
    file that does not exist is fatal; a file that is not declared is not
    read.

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

        //- electroModel of electroProperties
        word electroModel_;

        //- myocardiumModel of myocardiumProperties; empty for singleCell
        word myocardiumModel_;

        torsoCoupling::type torsoCoupling_;

        autoPtr<IOdictionary> myocardiumPtr_;
        autoPtr<IOdictionary> ionicPtr_;
        autoPtr<IOdictionary> conductionSystemPtr_;
        autoPtr<IOdictionary> torsoPtr_;
        autoPtr<IOdictionary> ecgPtr_;
        autoPtr<IOdictionary> activeTensionPtr_;

        //- ionicProperties with the entries of myocardiumProperties, or of
        //  electroProperties for singleCell
        autoPtr<dictionary> cellModelPtr_;


    // Private Member Functions

        //- IOobject of a file of the electro mesh, or of the case when
        //  inRegion is false; not registered
        IOobject io(const word& file, const bool inRegion = true) const;

        //- Path of a file relative to the case, for messages
        fileName path(const word& file, const bool inRegion = true) const;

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

    // Static Data

        //- File names of the electro dictionaries
        static const word rootFile;
        static const word myocardiumFile;
        static const word ionicFile;
        static const word conductionSystemFile;
        static const word torsoFile;
        static const word ecgFile;
        static const word activeTensionFile;


    // Constructors

        //- Read the dictionaries of the electro mesh region
        explicit electroDictionaries
        (
            const Time& runTime,
            const word& region = polyMesh::defaultRegion
        );


    // Selectors

        //- The electroModel of electroProperties, read alone
        static word readElectroModel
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

        //- electroModel of electroProperties
        const word& electroModelName() const
        {
            return electroModel_;
        }

        //- myocardiumModel of myocardiumProperties; empty for singleCell
        const word& myocardiumModel() const
        {
            return myocardiumModel_;
        }

        //- True for electroModel electrophysiology
        bool tissue() const;

        //- True unless myocardiumModel is eikonal without ionicCells
        bool integratesCellModel() const;

        //- none for singleCell
        torsoCoupling::type torsoCoupling() const
        {
            return torsoCoupling_;
        }

        //- electroProperties
        const dictionary& root() const
        {
            return root_;
        }

        //- myocardiumProperties; fatal for singleCell
        const dictionary& myocardium() const;

        //- ionicProperties, or nullptr for myocardiumModel eikonal without
        //  ionicCells
        const dictionary* ionicPtr() const
        {
            return ionicPtr_.get();
        }

        //- ionicProperties; fatal for myocardiumModel eikonal without
        //  ionicCells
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

        //- activeTensionProperties of singleCell, or nullptr with
        //  activeTension no and for electrophysiology
        const dictionary* activeTensionPtr() const
        {
            return activeTensionPtr_.get();
        }

        //- The ionicHeterogeneity that weights templates: that of
        //  ionicProperties, or of myocardiumProperties for eikonal;
        //  nullptr when there is none
        const dictionary* heterogeneityDict() const;

        //- The ionicHeterogeneity that weights templates, required
        const dictionary& heterogeneity() const;

        //- The dictionary the cell model of the myocardium, its verifier and
        //  pre-pacing are built from: ionicProperties with the entries of
        //  myocardiumProperties, or of electroProperties for singleCell;
        //  fatal for myocardiumModel eikonal without ionicCells
        const dictionary& cellModel() const;

        //- Write each file read as <file>.withDefaultValues
        void write();
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
