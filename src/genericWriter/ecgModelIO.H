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
    ecgModelIO

Description
    Static utility class for ECG model I/O operations.

Author
    Simao Nieto de Castro. All rights reserved.
    Philip Cardiff, UCD.

SourceFiles
    ecgModelIO.C
\*---------------------------------------------------------------------------*/

#ifndef ecgModelIO_H
#define ecgModelIO_H

#include "OFstream.H"
#include "autoPtr.H"
#include "wordList.H"
#include "pointField.H"
#include "scalarList.H"
#include "fileName.H"
#include "triSurface.H"
#include "Time.H"
#include "dictionary.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                         Class ecgModelIO Declaration
\*---------------------------------------------------------------------------*/

class ecgModelIO
{
public:

    // Constructors

        //- Not instantiable – all methods are static
        ecgModelIO() = delete;


    // Static Member Functions

        //- Open a time-series file, creating outDir, and write its column header
        static autoPtr<OFstream> openTimeSeries
        (
            const fileName& outDir,
            const word& filename,
            const wordList& electrodeNames
        );

        //- Append one data row: time followed by all values
        static void writeRow
        (
            OFstream& os,
            scalar time,
            const List<scalar>& values
        );

        //- Load the torsoSurface STL of dict, its face centres and output folder;
        //  null when the key is absent
        static autoPtr<triSurface> loadSurface
        (
            const dictionary& dict,
            const Time& runTime,
            pointField& faceCentres,
            fileName& vtkDir
        );

        //- Write face-centred values to vtkDir/phiT_<timeName>.vtk (VTK ASCII)
        static void writeSurfaceVtk
        (
            const triSurface& surf,
            const List<scalar>& phi,
            const fileName& vtkDir,
            const word& timeName,
            const word& fieldName = "phi"
        );
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
