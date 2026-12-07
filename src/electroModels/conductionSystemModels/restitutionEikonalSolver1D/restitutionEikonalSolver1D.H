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
    Foam::restitutionEikonalSolver1D

Description
    Restitution-aware eikonal activation-time solver for the 1D conduction
    graph. State is tracked via lastActTime per node; all regimes are expressed
    as beat-to-beat intervals (beatInterval = te - lastActTime):
      beatInterval < minBeatInterval   — refractory / relative refractory (block)
      beatInterval >= minBeatInterval  — excitable, activated by incoming wave
      beatInterval >= escapeInterval   — spontaneous firing (funny current)
    minBeatInterval = apdNominal + minimumDI90. CV is looked up from the
    receiving node's DI = beatInterval - apdNominal. Reports breakdown indicators. Multi-beat
    history is not tracked separately: activationTime (owned by
    conductionSystemDomain) is a single evolving field overwritten at each
    activation, and the write-time series across output directories is the
    re-activation history (same convention as the voltage solvers).

Author
    Simao Nieto de Castro. All rights reserved.

SourceFiles
    restitutionEikonalSolver1D.C
\*---------------------------------------------------------------------------*/

#ifndef restitutionEikonalSolver1D_H
#define restitutionEikonalSolver1D_H

#include "conductionSystemSolver.H"
#include "restitutionModel.H"
#include "fvMesh.H"
#include "overrideTypeName.H"
#include "scalarField.H"
#include "labelList.H"
#include "autoPtr.H"
#include "Switch.H"
#include "globalIOFields.H"

namespace Foam
{

class conductionSystemDomain;

/*---------------------------------------------------------------------------*\
                  Class restitutionEikonalSolver1D Declaration
\*---------------------------------------------------------------------------*/

class restitutionEikonalSolver1D
:
    public conductionSystemSolver
{
    autoPtr<restitutionModel> restitutionPtr_;

    scalarField lastActTime_;   //- time of last activation [s]; -GREAT if never fired
    scalarField DI_;
    //- Pending activation per node and the node it comes from; written
    //  with the time directories so a wave in transit survives a restart.
    scalarGlobalIOField nextTact_;
    labelList   activatedFrom_;
    scalarGlobalIOField nextTactSource_;

    labelList   blockCount_;
    labelList   wavebreakCount_;
    scalarField minDI_;

    scalar  apdNominal_;        //- constant APD [s] (dict: apdNominal)
    scalar  minimumDI90_;       //- calibrated capture boundary [s] (dict: minimumDI90)
    scalar  minBeatInterval_;   //- apdNominal + minimumDI90: minimum activation interval [s]
    scalar  escapeInterval_;    //- spontaneous firing beat-to-beat interval [s] (dict: escapeInterval)
    scalar  tStart_;            //- simulation start time [s]

    Switch  useEdgeConductance_;
    scalar  refConductance_;

    bool    initialised_;

    void initialiseState(conductionSystemDomain& domain, scalar t0);
    void importExternalActivations(conductionSystemDomain& domain, scalar tNow);

    restitutionEikonalSolver1D(const restitutionEikonalSolver1D&) = delete;
    void operator=(const restitutionEikonalSolver1D&) = delete;

public:

    OverrideTypeName("restitutionEikonalSolver1D");

    restitutionEikonalSolver1D
    (
        const fvMesh& mesh,
        const dictionary& solverCoeffs
    );

    virtual void advance
    (
        conductionSystemDomain& domain,
        scalar t0,
        scalar dt
    ) override;

    virtual void write() override;

    virtual bool requiresIonicModel() const override
    {
        return false;
    }

    virtual bool writesGraphVm() const override
    {
        return true;
    }

    //- Every node at the template's resting potential
    virtual bool initialVm(scalarField& Vm) const override;

    virtual void diagnosticFields
    (
        wordList& names,
        PtrList<scalarField>& fields
    ) const override;
};

} // End namespace Foam

#endif

// ************************************************************************* //
