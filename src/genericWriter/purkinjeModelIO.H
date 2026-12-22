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
    purkinjeModelIO

Description
    Static utility class for Purkinje network model I/O operations.

Author
    Simao Nieto de Castro. All rights reserved.
    Philip Cardiff, UCD.

SourceFiles
    purkinjeModelIO.C
\*---------------------------------------------------------------------------*/

#ifndef purkinjeModelIO_H
#define purkinjeModelIO_H

#include "OFstream.H"
#include "autoPtr.H"
#include "wordList.H"
#include "scalarList.H"
#include "fileName.H"
#include "pointField.H"
#include "labelList.H"
#include "scalarField.H"
#include "PtrList.H"
#include "globalIOFields.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                     Class purkinjeModelIO Declaration
\*---------------------------------------------------------------------------*/

class purkinjeModelIO
{
public:

    struct ResolvedTokens
    {
        wordList networkTokens;
        wordList ionicTokens;
        wordList unknownTokens;
    };

    // Constructors

        //- Not instantiable – all methods are static
        purkinjeModelIO() = delete;


    // Static Member Functions

        //- Export names the network writes itself, without an ionic model
        static const wordList& networkTokenNames();

        static ResolvedTokens filterTokens
        (
            const wordList& userExport,
            const char* const stateNames[],
            int nStates,
            const char* const algNames[],
            int nAlg
        );

        //- Open a time-series file and write its header; a restart keeps the rows
        //  up to startTime written under the same header
        static autoPtr<OFstream> openTimeSeries
        (
            const fileName& outDir,
            const word& filename,
            const wordList& columnNames,
            scalar startTime
        );

        //- Entries up to startTime of an existing .vtk.series file
        static void readVTKSeries
        (
            const fileName& seriesPath,
            scalar startTime,
            scalarList& times,
            wordList& filenames
        );

        //- Write a graph field held whole on every rank into the current
        //  time directory of the undecomposed case, from the master.
        static void writeGlobalField(scalarGlobalIOField& field);

        //- Read a field written by writeGlobalField onto every rank; false, with
        //  the field unchanged, when there is no file
        static bool readGlobalField(scalarGlobalIOField& field);

        //- Append one data row: time followed by all values
        static void writeRow
        (
            OFstream& os,
            scalar time,
            const List<scalar>& values
        );

        //- Write the .vtk.series sidecar from all (time, filename) pairs
        static void writeVTKSeries
        (
            const fileName&   seriesPath,
            const scalarList& times,
            const wordList&   filenames
        );

        //- Write the graph at one time step as a legacy VTK PolyData file in
        //  outDir; does nothing without node locations
        static void writeVTK
        (
            const fileName&     outDir,
            const word&         timeName,
            const label         timeStep,
            const pointField&   nodeLocations,
            const labelList&    edgeNodeA,
            const labelList&    edgeNodeB,
            const scalarField&  Vm1D,
            const scalarField&  Iion1D,
            const labelList&    pvjNodes,
            const scalarField&  terminalSource,
            bool                includeVmIion = true,
            const PtrList<scalarField>& ionicFields = PtrList<scalarField>(),
            const wordList&             ionicFieldNames = wordList()
        );
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
