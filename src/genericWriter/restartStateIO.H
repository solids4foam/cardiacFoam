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

Namespace
    Foam::restartStateIO

Description
    Binary restart files of the cell-model states (<Model>State): the file
    header, per-processor and global (master-written) row blocks, and the
    read and write helpers the ionic and active-tension models share.
\*---------------------------------------------------------------------------*/

#ifndef restartStateIO_H
#define restartStateIO_H

#include "OSspecific.H"
#include "fvMesh.H"
#include "PtrList.H"
#include "scalarField.H"
#include "error.H"
#include "Pstream.H"

#include <cmath>
#include <cstdint>
#include <fstream>
#include <string>

namespace Foam
{
namespace restartStateIO
{

static const std::uint32_t magic = 0x43524653;
static const std::uint32_t version = 1;

inline fileName path(const fvMesh& mesh, const word& name)
{
    return
        mesh.time().path()/mesh.time().timeName()/mesh.dbDir()/name;
}


//- Where a model's rows sit in its state file. By default each processor
//  writes and reads its own file. A global block shares one file, written
//  by the master in the case root: this processor holds rows
//  [start, start + n) of nGlobal.
struct Block
{
    bool global = false;
    label start = 0;
    label nGlobal = 0;
};


inline fileName globalPath(const fvMesh& mesh, const word& name)
{
    return
        mesh.time().globalPath()/mesh.time().timeName()/mesh.dbDir()/name;
}

template<class T>
inline void writeValue(std::ofstream& os, const T& value)
{
    os.write(reinterpret_cast<const char*>(&value), sizeof(T));
}


template<class T>
inline void readValue(std::ifstream& is, T& value, const fileName& statePath)
{
    is.read(reinterpret_cast<char*>(&value), sizeof(T));
    if (!is)
    {
        FatalErrorInFunction
            << "Unexpected end of restart state file " << statePath
            << exit(FatalError);
    }
}


//- Model name, states per row and number of rows of a state file
struct Header
{
    word model;
    label stride;
    label rows;
};


//- Read and check the format fields of a state file header
inline Header readHeader(std::ifstream& is, const fileName& statePath)
{
    std::uint32_t fileMagic = 0;
    std::uint32_t fileVersion = 0;
    std::uint32_t fileScalarSize = 0;
    std::uint32_t modelSize = 0;
    std::uint64_t fileStride = 0;
    std::uint64_t fileRows = 0;
    readValue(is, fileMagic, statePath);
    readValue(is, fileVersion, statePath);
    readValue(is, fileScalarSize, statePath);
    readValue(is, modelSize, statePath);
    readValue(is, fileStride, statePath);
    readValue(is, fileRows, statePath);

    if (modelSize == 0 || modelSize > 128)
    {
        FatalErrorInFunction
            << "Invalid restart state file " << statePath
            << exit(FatalError);
    }

    std::string fileModel(modelSize, '\0');
    is.read(&fileModel[0], modelSize);
    if (!is)
    {
        FatalErrorInFunction
            << "Unexpected end of restart state file " << statePath
            << exit(FatalError);
    }

    if
    (
        fileMagic != magic
     || fileVersion != version
     || fileScalarSize != sizeof(scalar)
    )
    {
        FatalErrorInFunction
            << "Invalid restart state file " << statePath
            << exit(FatalError);
    }

    Header header;
    header.model = word(fileModel);
    header.stride = label(fileStride);
    header.rows = label(fileRows);
    return header;
}


inline void validateHeader
(
    const word& model,
    const label stride,
    const label nRows,
    std::ifstream& is,
    const fileName& statePath
)
{
    const Header header = readHeader(is, statePath);

    if
    (
        header.model != model
     || header.stride != stride
     || header.rows != nRows
    )
    {
        FatalErrorInFunction
            << "Invalid restart state file " << statePath
            << exit(FatalError);
    }
}

inline void writeHeader
(
    const word& model,
    const label stride,
    const label nRows,
    std::ofstream& os
)
{
    const std::uint32_t scalarSize = sizeof(scalar);
    const std::uint32_t modelSize = model.size();
    const std::uint64_t fileStride = stride;
    const std::uint64_t fileRows = nRows;
    writeValue(os, magic);
    writeValue(os, version);
    writeValue(os, scalarSize);
    writeValue(os, modelSize);
    writeValue(os, fileStride);
    writeValue(os, fileRows);
    os.write(model.c_str(), modelSize);
    if (!os)
    {
        FatalErrorInFunction
            << "Cannot write restart state file for " << model
            << exit(FatalError);
    }
}


inline scalar readScalar(std::ifstream& is, const fileName& statePath)
{
    scalar value = 0.0;
    readValue(is, value, statePath);
    return value;
}


inline void writeScalar
(
    std::ofstream& os,
    const scalar value,
    const fileName& statePath
)
{
    writeValue(os, value);
    if (!os)
    {
        FatalErrorInFunction
            << "Cannot write restart state file " << statePath
            << exit(FatalError);
    }
}

inline void checkValue(const scalar value, const fileName& statePath)
{
    if (!std::isfinite(static_cast<double>(value)))
    {
        FatalErrorInFunction
            << "Non-finite value in restart state file " << statePath
            << exit(FatalError);
    }
}


//- Stem of the file holding the cell of each row of a block's state file
static const char* const blockCells = "ionicModelCells";

//- File holding the cell of each row of a block's state file
inline word blockCellsName(const word& block)
{
    return IOobject::groupName(blockCells, block);
}


//- Write the cell of each row of a block's state file
inline void writeBlockCells(const fileName& cellsPath, const labelUList& cells)
{
    mkDir(cellsPath.path());
    std::ofstream os(cellsPath.c_str(), std::ios::binary | std::ios::trunc);
    if (!os)
    {
        FatalErrorInFunction
            << "Cannot write restart state file " << cellsPath
            << exit(FatalError);
    }
    writeHeader(blockCells, 1, cells.size(), os);
    for (const label celli : cells)
    {
        writeScalar(os, scalar(celli), cellsPath);
    }
}


//- Read the cell of each row of a block's state file
inline labelList readBlockCells(const fileName& cellsPath)
{
    std::ifstream is(cellsPath.c_str(), std::ios::binary);
    if (!is)
    {
        FatalErrorInFunction
            << "Cannot read restart state file " << cellsPath
            << exit(FatalError);
    }
    const Header header = readHeader(is, cellsPath);
    if (header.model != blockCells || header.stride != 1)
    {
        FatalErrorInFunction
            << cellsPath << " is not a block cell list"
            << exit(FatalError);
    }
    labelList cells(header.rows);
    forAll(cells, rowi)
    {
        const scalar value = readScalar(is, cellsPath);
        cells[rowi] = label(value);
        if (value < 0 || scalar(cells[rowi]) != value)
        {
            FatalErrorInFunction
                << "Invalid cell " << value << " in " << cellsPath
                << exit(FatalError);
        }
    }
    return cells;
}


//- State vector of a single-cell state file; stride < 0 accepts any size
inline scalarField readSingleCellState
(
    const fileName& statePath,
    const word& model,
    label& stride
)
{
    std::ifstream is(statePath.c_str(), std::ios::binary);
    if (!is)
    {
        FatalErrorInFunction
            << "Cannot open state file " << statePath
            << exit(FatalError);
    }

    const Header header = readHeader(is, statePath);

    if (header.model != model)
    {
        FatalErrorInFunction
            << "State file " << statePath << " is for ionic model '"
            << header.model << "', but the case uses '" << model << "'."
            << exit(FatalError);
    }

    if (header.rows != 1)
    {
        FatalErrorInFunction
            << "State file " << statePath << " holds " << header.rows
            << " cells; a single-cell state file is required."
            << exit(FatalError);
    }

    if (stride >= 0 && header.stride != stride)
    {
        FatalErrorInFunction
            << "State file " << statePath << " has " << header.stride
            << " states per cell; the other region files have " << stride
            << "."
            << exit(FatalError);
    }
    stride = header.stride;

    scalarField state(stride);
    forAll(state, stateI)
    {
        state[stateI] = readScalar(is, statePath);
        checkValue(state[stateI], statePath);
    }

    return state;
}

inline bool readStates
(
    const fvMesh& mesh,
    const word& model,
    const word& stateName,
    const label stride,
    PtrList<scalarField>& states,
    const Block& block = Block()
)
{
    const fileName statePath =
        block.global ? globalPath(mesh, stateName) : path(mesh, stateName);
    if (!isFile(statePath))
    {
        return false;
    }
    std::ifstream is(statePath.c_str(), std::ios::binary);
    if (!is)
    {
        FatalErrorInFunction
            << "Cannot read restart state file " << statePath
            << exit(FatalError);
    }
    if (block.global)
    {
        validateHeader(model, stride, block.nGlobal, is, statePath);
        if (block.start < 0 || block.start + states.size() > block.nGlobal)
        {
            FatalErrorInFunction
                << "Rows [" << block.start << ", "
                << block.start + states.size() << ") lie outside the "
                << block.nGlobal << " rows of " << statePath
                << exit(FatalError);
        }
        is.seekg
        (
            std::streamoff(block.start)*stride*sizeof(scalar),
            std::ios::cur
        );
    }
    else
    {
        validateHeader(model, stride, states.size(), is, statePath);
    }
    forAll(states, integrationPtI)
    {
        forAll(states[integrationPtI], stateI)
        {
            states[integrationPtI][stateI] = readScalar(is, statePath);
            checkValue(states[integrationPtI][stateI], statePath);
        }
    }
    return true;
}

inline void writeStates
(
    const fvMesh& mesh,
    const word& model,
    const word& stateName,
    const label stride,
    const PtrList<scalarField>& states,
    const Block& block = Block()
)
{
    if (block.global)
    {
        // Every processor's rows, in processor order, to the master
        scalarField localRows(states.size()*stride);
        label rowI = 0;
        forAll(states, integrationPtI)
        {
            forAll(states[integrationPtI], stateI)
            {
                localRows[rowI++] = states[integrationPtI][stateI];
            }
        }
        List<scalarField> allRows(Pstream::nProcs());
        allRows[Pstream::myProcNo()] = localRows;
        Pstream::gatherList(allRows);

        if (!Pstream::master())
        {
            return;
        }

        const fileName statePath = globalPath(mesh, stateName);
        mkDir(statePath.path());
        std::ofstream os(statePath.c_str(), std::ios::binary | std::ios::trunc);
        if (!os)
        {
            FatalErrorInFunction
                << "Cannot write restart state file " << statePath
                << exit(FatalError);
        }

        label nRows = 0;
        forAll(allRows, proci)
        {
            nRows += allRows[proci].size()/stride;
        }
        if (nRows != block.nGlobal)
        {
            FatalErrorInFunction
                << "Gathered " << nRows << " rows for " << statePath
                << ", expected " << block.nGlobal
                << exit(FatalError);
        }

        writeHeader(model, stride, nRows, os);
        forAll(allRows, proci)
        {
            forAll(allRows[proci], valueI)
            {
                checkValue(allRows[proci][valueI], statePath);
                writeScalar(os, allRows[proci][valueI], statePath);
            }
        }
        return;
    }

    const fileName statePath = path(mesh, stateName);
    std::ofstream os(statePath.c_str(), std::ios::binary | std::ios::trunc);
    if (!os)
    {
        FatalErrorInFunction
            << "Cannot write restart state file " << statePath
            << exit(FatalError);
    }
    writeHeader(model, stride, states.size(), os);
    forAll(states, integrationPtI)
    {
        forAll(states[integrationPtI], stateI)
        {
            checkValue(states[integrationPtI][stateI], statePath);
            writeScalar(os, states[integrationPtI][stateI], statePath);
        }
    }
}


inline bool readStates
(
    const fvMesh& mesh,
    const word& model,
    const label stride,
    PtrList<scalarField>& states
)
{
    return readStates(mesh, model, model + "State", stride, states);
}


inline void writeStates
(
    const fvMesh& mesh,
    const word& model,
    const label stride,
    const PtrList<scalarField>& states
)
{
    writeStates(mesh, model, model + "State", stride, states);
}

}
}

#endif
