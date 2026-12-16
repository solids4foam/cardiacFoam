/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2026 cardiacFoam authors
-------------------------------------------------------------------------------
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

Application
    redistributeRestartState

Description
    Moves the restart state files (<model>State) that cardiacFoam's ionic and
    active-tension models write across the processor boundary, which
    decomposePar and reconstructPar leave alone.

    By default it reconstructs: for every selected time, the files found in
    processor0/<time>/<region>/ are gathered with each processor's
    cellProcAddressing into <time>/<region>/<model>State of the undecomposed
    case. With -decompose it scatters the undecomposed files into the
    processor directories instead.

    A state file holds one row per cell, in ascending cell order. When the
    myocardium is solved on a cellZone (cellZone in myocardiumProperties,
    read through electroDictionaries), its states hold one row per cell of
    the zone, in ascending cell order, as fvMeshSubset numbers the cells of
    the myocardium mesh. A file is moved by the layout whose row counts it
    matches on every processor (reconstruction) or in the undecomposed case
    (-decompose); a file that matches neither is skipped with a warning, and
    one that matches two different layouts is a fatal error. The state of an
    ionicModels block, <Model>State.<block>, holds one row per cell of the
    block, and ionicModelCells.<block> beside it the cell of each row; both
    are moved together. With a myocardium cellZone, block states are not
    supported yet and are skipped with a warning.

Usage
    redistributeRestartState [-decompose] [-region <name>] [time options]
\*---------------------------------------------------------------------------*/

#include "argList.H"
#include "Time.H"
#include "timeSelector.H"
#include "polyMesh.H"
#include "labelIOList.H"
#include "OSspecific.H"
#include "OStringStream.H"
#include "fileOperation.H"
#include "restartStateIO.H"
#include "IOdictionary.H"
#include "bitSet.H"
#include "electroDictionaries.H"

#include <fstream>

using namespace Foam;

namespace
{

//- The <model>State files in a directory, sorted
wordList stateFiles(const fileName& dir)
{
    wordList found;
    if (!isDir(dir))
    {
        return found;
    }
    for (const fileName& f : readDir(dir, fileName::FILE))
    {
        if (f.ends_with("State"))
        {
            found.append(word(f));
        }
    }
    Foam::sort(found);
    return found;
}


//- The cellZone the myocardium is solved on: null when the myocardium is
//  the whole mesh, and for a region without electro dictionaries (the solid
//  of an electromechanics case) or without a myocardium (singleCell). The
//  dictionaries are read by electroDictionaries, the one reader of their
//  layout.
word myocardiumZone
(
    const Time& runTime,
    const word& regionName,
    const word& regionDir
)
{
    IOobject rootIO
    (
        electroDictionaries::rootFile,
        runTime.constant(),
        regionDir,
        runTime,
        IOobject::NO_READ,
        IOobject::NO_WRITE,
        IOobject::NO_REGISTER
    );
    if (!rootIO.typeHeaderOk<IOdictionary>(false))
    {
        return word::null;
    }
    const electroDictionaries dictionaries(runTime, regionName);
    if (!dictionaries.tissue())
    {
        return word::null;
    }
    return dictionaries.myocardium().getOrDefault<word>("cellZone", word::null);
}


//- The cells the rows of a state file belong to, in the undecomposed case
//  and on each processor, in ascending cell order
struct rowLayout
{
    //- What the rows are, for the log
    Foam::string description;

    //- Undecomposed cell of each row
    labelList cells;

    //- Processor cell of each row, per processor
    List<labelList> procCells;

    //- Row of each undecomposed cell, -1 for a cell with no row
    labelList rowOfCell;

    //- Set rowOfCell from cells
    void setRowOfCell(const label nGlobalCells)
    {
        rowOfCell.setSize(nGlobalCells);
        rowOfCell = -1;
        forAll(cells, rowi)
        {
            rowOfCell[cells[rowi]] = rowi;
        }
    }
};


//- One row per cell of the mesh
rowLayout meshLayout
(
    const List<labelList>& addressing,
    const label nGlobalCells
)
{
    rowLayout layout;
    layout.description = "cells";
    layout.cells = identity(nGlobalCells);
    layout.procCells.setSize(addressing.size());
    forAll(addressing, proci)
    {
        layout.procCells[proci] = identity(addressing[proci].size());
    }
    layout.setRowOfCell(nGlobalCells);
    return layout;
}


//- One row per cell of a cellZone of the undecomposed mesh. On a processor
//  the rows are its cells of the zone, in ascending order, the cells of the
//  myocardium mesh that fvMeshSubset builds there.
rowLayout zoneLayout
(
    const Time& runTime,
    const word& regionName,
    const word& regionDir,
    const word& zoneName,
    const List<labelList>& addressing,
    const label nGlobalCells
)
{
    const polyMesh mesh
    (
        IOobject
        (
            regionName,
            runTime.findInstance(regionDir/polyMesh::meshSubDir, "points"),
            runTime,
            IOobject::MUST_READ
        )
    );
    if (mesh.nCells() != nGlobalCells)
    {
        FatalErrorInFunction
            << "The undecomposed mesh has " << mesh.nCells()
            << " cells, the processors address " << nGlobalCells
            << exit(FatalError);
    }
    const label zoneId = mesh.cellZones().findZoneID(zoneName);
    if (zoneId < 0)
    {
        FatalErrorInFunction
            << "The myocardium cellZone " << zoneName
            << " is not a cellZone of the undecomposed mesh"
            << exit(FatalError);
    }
    const bitSet inZone(nGlobalCells, mesh.cellZones()[zoneId]);

    rowLayout layout;
    layout.description = "cells of cellZone " + zoneName;
    layout.cells = inZone.sortedToc();
    layout.procCells.setSize(addressing.size());
    forAll(addressing, proci)
    {
        const labelList& addr = addressing[proci];
        DynamicList<label> cells;
        forAll(addr, celli)
        {
            if (inZone.test(addr[celli]))
            {
                cells.append(celli);
            }
        }
        layout.procCells[proci].transfer(cells);
    }
    layout.setRowOfCell(nGlobalCells);
    return layout;
}


//- Whether a layout's processor row counts are procRows on every processor
bool matchesProcessors(const rowLayout& layout, const labelList& procRows)
{
    forAll(procRows, proci)
    {
        if (procRows[proci] != layout.procCells[proci].size())
        {
            return false;
        }
    }
    return true;
}


//- The layout of a state file with these row counts: the undecomposed count
//  for -decompose, one count per processor for reconstruction. Null when
//  none matches; fatal when the mesh and a different zone layout both match.
//  A zone that is the whole mesh is the mesh layout.
const rowLayout* layoutOf
(
    const fileName& statePath,
    const label serialRows,
    const labelList& procRows,
    const rowLayout& cellRows,
    const rowLayout* zoneRowsPtr
)
{
    const bool decompose = procRows.empty();
    const auto matches = [&](const rowLayout& layout)
    {
        return
            decompose
          ? serialRows == layout.cells.size()
          : matchesProcessors(layout, procRows);
    };

    const bool mesh = matches(cellRows);
    const bool zone =
        zoneRowsPtr
     && zoneRowsPtr->cells.size() != cellRows.cells.size()
     && matches(*zoneRowsPtr);

    if (mesh && zone)
    {
        FatalErrorInFunction
            << statePath << ": the row counts match both the cells of the"
            << " mesh and the " << zoneRowsPtr->description.c_str()
            << exit(FatalError);
    }
    if (mesh)
    {
        return &cellRows;
    }
    if (zone)
    {
        return zoneRowsPtr;
    }
    return nullptr;
}


//- The layouts a state file may have, for the skip warning
Foam::string describeLayouts
(
    const rowLayout& cellRows,
    const rowLayout* zoneRowsPtr
)
{
    Foam::string text("the " + cellRows.description + " of the mesh");
    if (zoneRowsPtr)
    {
        text += " or the " + zoneRowsPtr->description;
    }
    return text;
}


//- The ionicModels blocks with a cell list in a directory, sorted
wordList blocksIn(const fileName& dir)
{
    const word prefix(word(restartStateIO::blockCells) + ".");
    wordList found;
    if (!isDir(dir))
    {
        return found;
    }
    for (const fileName& f : readDir(dir, fileName::FILE))
    {
        if (f.starts_with(prefix))
        {
            found.append(word(f.substr(prefix.size())));
        }
    }
    Foam::sort(found);
    return found;
}


//- The <Model>State.<block> file in a directory, null when absent
word blockStateFile(const fileName& dir, const word& block)
{
    word found;
    if (!isDir(dir))
    {
        return found;
    }
    for (const fileName& f : readDir(dir, fileName::FILE))
    {
        const auto dot = f.rfind('.');
        if
        (
            dot != std::string::npos
         && f.substr(dot + 1) == block
         && Foam::string(f.substr(0, dot)).ends_with("State")
        )
        {
            if (!found.empty())
            {
                FatalErrorInFunction
                    << dir << " holds two restart states of block " << block
                    << ": " << found << " and " << f << exit(FatalError);
            }
            found = word(f);
        }
    }
    return found;
}


//- Time directory of a region, in the case or a processor directory
fileName regionTimeDir
(
    const fileName& casePath,
    const word& timeName,
    const word& regionDir
)
{
    return regionDir.empty() ? casePath/timeName : casePath/timeName/regionDir;
}


//- Read the states behind a validated header into a flat array
void readBody
(
    std::ifstream& is,
    scalarField& data,
    const fileName& statePath
)
{
    is.read
    (
        reinterpret_cast<char*>(data.data()),
        std::streamsize(data.size()*sizeof(scalar))
    );
    if (!is)
    {
        FatalErrorInFunction
            << "Unexpected end of restart state file " << statePath
            << exit(FatalError);
    }
    for (const scalar value : data)
    {
        restartStateIO::checkValue(value, statePath);
    }
}


//- Write a state file: header plus a flat array of rows*stride values
void writeState
(
    const fileName& statePath,
    const word& model,
    const label stride,
    const label rows,
    const scalarField& data
)
{
    mkDir(statePath.path());
    std::ofstream os(statePath.c_str(), std::ios::binary | std::ios::trunc);
    if (!os)
    {
        FatalErrorInFunction
            << "Cannot write restart state file " << statePath
            << exit(FatalError);
    }
    restartStateIO::writeHeader(model, stride, rows, os);
    os.write
    (
        reinterpret_cast<const char*>(data.cdata()),
        std::streamsize(data.size()*sizeof(scalar))
    );
    if (!os)
    {
        FatalErrorInFunction
            << "Cannot write restart state file " << statePath
            << exit(FatalError);
    }
}


//- Open a state file and read its header
restartStateIO::Header openState
(
    const fileName& statePath,
    std::ifstream& is
)
{
    is.open(statePath.c_str(), std::ios::binary);
    if (!is)
    {
        FatalErrorInFunction
            << "Cannot read restart state file " << statePath
            << exit(FatalError);
    }
    return restartStateIO::readHeader(is, statePath);
}

//- Gather block's state and cell list from the processors; files written
label gatherBlock
(
    const fileName& serialDir,
    const List<fileName>& procDirs,
    const List<labelList>& addressing,
    const word& block,
    const word& timeName
)
{
    const word cellsName(restartStateIO::blockCellsName(block));
    word stateName;
    word model;
    label stride = -1;
    DynamicList<label> globalCells;
    DynamicList<scalar> rows;

    forAll(procDirs, proci)
    {
        const fileName cellsPath = procDirs[proci]/cellsName;
        if (!isFile(cellsPath))
        {
            FatalErrorInFunction
                << cellsPath << " is missing: every processor writes the cell"
                << " list of block " << block << exit(FatalError);
        }
        const labelList cells(restartStateIO::readBlockCells(cellsPath));
        const word name(blockStateFile(procDirs[proci], block));
        if (name.empty())
        {
            if (cells.size())
            {
                FatalErrorInFunction
                    << procDirs[proci] << " has no restart state for the "
                    << cells.size() << " cells of block " << block
                    << exit(FatalError);
            }
            continue;
        }

        const fileName statePath = procDirs[proci]/name;
        std::ifstream is;
        const restartStateIO::Header header = openState(statePath, is);
        if (stateName.empty())
        {
            stateName = name;
            model = header.model;
            stride = header.stride;
        }
        else if
        (
            name != stateName || header.model != model || header.stride != stride
        )
        {
            FatalErrorInFunction
                << statePath << " holds " << header.model << " x "
                << header.stride << ", another processor holds " << stateName
                << " with " << model << " x " << stride << exit(FatalError);
        }
        if (header.rows != cells.size())
        {
            FatalErrorInFunction
                << statePath << " has " << header.rows << " rows, "
                << cellsPath << " lists " << cells.size() << " cells"
                << exit(FatalError);
        }

        scalarField procData(header.rows*stride);
        readBody(is, procData, statePath);

        const labelList& addr = addressing[proci];
        forAll(cells, rowi)
        {
            if (cells[rowi] >= addr.size())
            {
                FatalErrorInFunction
                    << cellsPath << " lists cell " << cells[rowi] << " of "
                    << addr.size() << exit(FatalError);
            }
            globalCells.append(addr[cells[rowi]]);
            for (label s = 0; s < stride; ++s)
            {
                rows.append(procData[rowi*stride + s]);
            }
        }
    }

    if (stateName.empty())
    {
        return 0;
    }

    // Rows in ascending cell order, as the undecomposed block reads them
    const labelList order(sortedOrder(globalCells));
    labelList cells(order.size());
    scalarField data(order.size()*stride);
    forAll(order, rowi)
    {
        cells[rowi] = globalCells[order[rowi]];
        if (rowi && cells[rowi] == cells[rowi - 1])
        {
            FatalErrorInFunction
                << "Cell " << cells[rowi] << " is in block " << block
                << " on two processors" << exit(FatalError);
        }
        for (label s = 0; s < stride; ++s)
        {
            data[rowi*stride + s] = rows[order[rowi]*stride + s];
        }
    }

    writeState(serialDir/stateName, model, stride, cells.size(), data);
    restartStateIO::writeBlockCells(serialDir/cellsName, cells);
    Info<< "    " << stateName << " at time " << timeName << ": "
        << cells.size() << " cells x " << stride << " states from "
        << procDirs.size() << " processors" << nl;
    return 1;
}


//- Scatter block's state and cell list to the processors; files written
label scatterBlock
(
    const fileName& serialDir,
    const List<fileName>& procDirs,
    const List<labelList>& addressing,
    const label nGlobalCells,
    const word& block,
    const word& timeName
)
{
    const word cellsName(restartStateIO::blockCellsName(block));
    const fileName cellsPath = serialDir/cellsName;
    const labelList cells(restartStateIO::readBlockCells(cellsPath));
    const word stateName(blockStateFile(serialDir, block));
    if (stateName.empty())
    {
        if (cells.size())
        {
            FatalErrorInFunction
                << serialDir << " has no restart state for the "
                << cells.size() << " cells of block " << block
                << exit(FatalError);
        }
        return 0;
    }

    const fileName statePath = serialDir/stateName;
    std::ifstream is;
    const restartStateIO::Header header = openState(statePath, is);
    if (header.rows != cells.size())
    {
        FatalErrorInFunction
            << statePath << " has " << header.rows << " rows, "
            << cellsPath << " lists " << cells.size() << " cells"
            << exit(FatalError);
    }
    const label stride = header.stride;
    scalarField data(header.rows*stride);
    readBody(is, data, statePath);

    labelList rowOfCell(nGlobalCells, -1);
    forAll(cells, rowi)
    {
        if (cells[rowi] >= nGlobalCells || rowOfCell[cells[rowi]] >= 0)
        {
            FatalErrorInFunction
                << cellsPath << " lists cell " << cells[rowi]
                << " twice or outside the " << nGlobalCells << " cells"
                << exit(FatalError);
        }
        rowOfCell[cells[rowi]] = rowi;
    }

    forAll(procDirs, proci)
    {
        const labelList& addr = addressing[proci];
        DynamicList<label> procCells;
        forAll(addr, celli)
        {
            if (rowOfCell[addr[celli]] >= 0)
            {
                procCells.append(celli);
            }
        }

        scalarField procData(procCells.size()*stride);
        forAll(procCells, rowi)
        {
            const label row = rowOfCell[addr[procCells[rowi]]];
            for (label s = 0; s < stride; ++s)
            {
                procData[rowi*stride + s] = data[row*stride + s];
            }
        }

        writeState
        (
            procDirs[proci]/stateName,
            header.model,
            stride,
            procCells.size(),
            procData
        );
        restartStateIO::writeBlockCells(procDirs[proci]/cellsName, procCells);
    }

    Info<< "    " << stateName << " at time " << timeName << ": "
        << cells.size() << " cells x " << stride << " states to "
        << procDirs.size() << " processors" << nl;
    return 1;
}

} // End anonymous namespace


int main(int argc, char *argv[])
{
    argList::addNote
    (
        "Gather the per-processor restart state files (<model>State) of"
        " cardiacFoam's ionic and active-tension models into the undecomposed"
        " case, or scatter them into the processor directories with"
        " -decompose. decomposePar and reconstructPar leave these files alone."
    );
    timeSelector::addOptions(true, true);
    argList::addBoolOption
    (
        "decompose",
        "Scatter <time>/<model>State into the processor directories"
        " instead of gathering"
    );
    #include "addRegionOption.H"
    #include "setRootCase.H"
    #include "createTime.H"

    const word regionName =
        args.getOrDefault<word>("region", polyMesh::defaultRegion);
    const word regionDir = polyMesh::regionName(regionName);
    const bool decompose = args.found("decompose");

    const label nProcs =
    (
        regionDir.empty()
      ? fileHandler().nProcs(args.path())
      : fileHandler().nProcs(args.path(), regionName)
    );
    if (nProcs == 0)
    {
        FatalErrorInFunction
            << "No processor directories found in " << args.path()
            << exit(FatalError);
    }
    if (!regionDir.empty())
    {
        Info<< "Using region: " << regionName << nl;
    }
    Info<< "Processors: " << nProcs << nl << endl;

    // Processor databases and cell addressing
    PtrList<Time> procTimes(nProcs);
    List<labelList> addressing(nProcs);
    label nGlobalCells = 0;
    forAll(procTimes, proci)
    {
        procTimes.set
        (
            proci,
            new Time
            (
                Time::controlDictName,
                args.rootPath(),
                args.caseName()/("processor" + Foam::name(proci))
            )
        );
        labelIOList addr
        (
            IOobject
            (
                "cellProcAddressing",
                procTimes[proci].constant(),
                regionDir/polyMesh::meshSubDir,
                procTimes[proci],
                IOobject::MUST_READ,
                IOobject::NO_WRITE,
                IOobject::NO_REGISTER
            )
        );
        addressing[proci].transfer(addr);
        if (addressing[proci].size())
        {
            nGlobalCells = max(nGlobalCells, max(addressing[proci]) + 1);
        }
    }

    label nProcCells = 0;
    forAll(addressing, proci)
    {
        nProcCells += addressing[proci].size();
    }
    if (nProcCells != nGlobalCells)
    {
        FatalErrorInFunction
            << "cellProcAddressing covers " << nProcCells
            << " cells but addresses " << nGlobalCells
            << exit(FatalError);
    }

    const instantList timeDirs =
    (
        decompose
      ? timeSelector::select(runTime.times(), args)
      : timeSelector::select(procTimes[0].times(), args)
    );
    if (timeDirs.empty())
    {
        Info<< "No times selected" << nl << endl;
        return 0;
    }

    label nFiles = 0;

    // The rows of a state file: the cells of the mesh, or with a myocardium
    // cellZone the cells of the zone
    const rowLayout cellRows(meshLayout(addressing, nGlobalCells));
    const word zoneName(myocardiumZone(runTime, regionName, regionDir));
    autoPtr<rowLayout> zoneRowsPtr;
    if (!zoneName.empty())
    {
        zoneRowsPtr.reset
        (
            new rowLayout
            (
                zoneLayout
                (
                    runTime, regionName, regionDir, zoneName,
                    addressing, nGlobalCells
                )
            )
        );
        Info<< "Myocardium: cellZone " << zoneName << ", "
            << zoneRowsPtr->cells.size() << " cells" << nl << endl;
    }

    for (const instant& t : timeDirs)
    {
        const word& timeName = t.name();
        const fileName serialDir = regionTimeDir(args.path(), timeName, regionDir);

        List<fileName> procDirs(nProcs);
        forAll(procDirs, proci)
        {
            procDirs[proci] =
                regionTimeDir(procTimes[proci].path(), timeName, regionDir);
        }

        const wordList blocks
        (
            decompose ? blocksIn(serialDir) : blocksIn(procDirs[0])
        );
        for (const word& block : blocks)
        {
            if (zoneRowsPtr)
            {
                WarningInFunction
                    << "Block " << block << " at time " << timeName
                    << ": block states are not supported with a myocardium"
                    << " cellZone and are not moved; a restart from this"
                    << " time lacks them" << endl;
            }
            else if (decompose)
            {
                nFiles += scatterBlock(serialDir, procDirs, addressing, nGlobalCells, block, timeName);
            }
            else
            {
                nFiles += gatherBlock(serialDir, procDirs, addressing, block, timeName);
            }
        }

        if (decompose)
        {
            for (const word& name : stateFiles(serialDir))
            {
                const fileName statePath = serialDir/name;
                std::ifstream is;
                const restartStateIO::Header header = openState(statePath, is);
                const rowLayout* layoutPtr =
                    layoutOf
                    (
                        statePath, header.rows, labelList(),
                        cellRows, zoneRowsPtr.get()
                    );
                if (!layoutPtr)
                {
                    WarningInFunction
                        << statePath << ": " << header.rows << " rows, not "
                        << describeLayouts(cellRows, zoneRowsPtr.get()).c_str()
                        << "; not decomposed" << endl;
                    continue;
                }
                const rowLayout& layout = *layoutPtr;
                const label stride = header.stride;
                scalarField data(header.rows*stride);
                readBody(is, data, statePath);

                forAll(addressing, proci)
                {
                    const labelList& addr = addressing[proci];
                    const labelList& cells = layout.procCells[proci];
                    scalarField procData(cells.size()*stride);
                    forAll(cells, rowi)
                    {
                        const label serialRow =
                            layout.rowOfCell[addr[cells[rowi]]];
                        for (label s = 0; s < stride; ++s)
                        {
                            procData[rowi*stride + s] =
                                data[serialRow*stride + s];
                        }
                    }
                    writeState
                    (
                        regionTimeDir
                        (
                            procTimes[proci].path(), timeName, regionDir
                        )/name,
                        header.model,
                        stride,
                        cells.size(),
                        procData
                    );
                }
                Info<< "    " << name << " at time " << timeName << ": "
                    << header.rows << ' ' << layout.description.c_str()
                    << " x " << stride << " states to " << nProcs
                    << " processors" << nl;
                ++nFiles;
            }
        }
        else
        {
            const fileName proc0Dir =
                regionTimeDir(procTimes[0].path(), timeName, regionDir);

            for (const word& name : stateFiles(proc0Dir))
            {
                // The row count of every processor's file chooses the layout
                labelList procRows(nProcs);
                forAll(procRows, proci)
                {
                    std::ifstream is;
                    procRows[proci] =
                        openState
                        (
                            regionTimeDir
                            (
                                procTimes[proci].path(), timeName, regionDir
                            )/name,
                            is
                        ).rows;
                }
                const rowLayout* layoutPtr =
                    layoutOf
                    (
                        proc0Dir/name, -1, procRows,
                        cellRows, zoneRowsPtr.get()
                    );
                if (!layoutPtr)
                {
                    WarningInFunction
                        << name << " at time " << timeName
                        << ": the processor row counts " << procRows
                        << " are not "
                        << describeLayouts(cellRows, zoneRowsPtr.get()).c_str()
                        << "; not reconstructed" << endl;
                    continue;
                }
                const rowLayout& layout = *layoutPtr;

                word model;
                label stride = -1;
                scalarField data;

                forAll(addressing, proci)
                {
                    const labelList& addr = addressing[proci];
                    const labelList& cells = layout.procCells[proci];
                    const fileName statePath =
                        regionTimeDir(procTimes[proci].path(), timeName, regionDir)/name;
                    std::ifstream is;
                    const restartStateIO::Header header = openState(statePath, is);

                    if (proci == 0)
                    {
                        model = header.model;
                        stride = header.stride;
                        data.resize(layout.cells.size()*stride);
                    }
                    else if (header.model != model || header.stride != stride)
                    {
                        FatalErrorInFunction
                            << statePath << " holds " << header.model << " x "
                            << header.stride << ", processor0 holds "
                            << model << " x " << stride
                            << exit(FatalError);
                    }

                    scalarField procData(cells.size()*stride);
                    readBody(is, procData, statePath);
                    forAll(cells, rowi)
                    {
                        const label serialRow =
                            layout.rowOfCell[addr[cells[rowi]]];
                        for (label s = 0; s < stride; ++s)
                        {
                            data[serialRow*stride + s] =
                                procData[rowi*stride + s];
                        }
                    }
                }

                writeState
                (
                    serialDir/name, model, stride, layout.cells.size(), data
                );
                Info<< "    " << name << " at time " << timeName << ": "
                    << layout.cells.size() << ' '
                    << layout.description.c_str() << " x " << stride
                    << " states from " << nProcs << " processors" << nl;
                ++nFiles;
            }
        }
    }

    if (nFiles == 0)
    {
        Info<< "No restart state files found in the selected times" << nl;
    }

    Info<< nl << "End" << nl << endl;
    return 0;
}


// ************************************************************************* //
