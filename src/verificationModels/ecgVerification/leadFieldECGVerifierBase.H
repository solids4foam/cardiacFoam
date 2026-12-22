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
    leadFieldECGVerifierBase

Description
    The channels and error norms shared by the lead-field ECG verifiers.

SourceFiles
    leadFieldECGVerifierBase.C

Author
    Simao Nieto de Castro. All rights reserved.
\*---------------------------------------------------------------------------*/

#ifndef leadFieldECGVerifierBase_H
#define leadFieldECGVerifierBase_H

#include "ecgVerificationModel.H"
#include "leadFieldECG.H"
#include "leadFieldAdjoint.H"
#include "conductorLinearSolve.H"
#include "OFstream.H"
#include "FixedList.H"

namespace Foam
{

class leadFieldECGVerifierBase
:
    public ecgVerificationModel
{
    //- Running L1, L2 and Linf of an error over the samples
    struct errorNorms
    {
        scalar l1 = 0;
        scalar l2 = 0;
        scalar linf = 0;

        void add(const scalar e)
        {
            l1 += mag(e);
            l2 += sqr(e);
            linf = max(linf, mag(e));
        }
    };

    //- Lead fields of the torsoECG solver; null until the first sample
    const leadFieldECG* leadFieldPtr_;

    labelList electrodeCells_;
    List<point> electrodeCentroids_;

    //- Centroid of the pinned cell (gauge of the exact potential)
    point referenceCentroid_;

    //- Direct forward potentials for Vm_h and for the exact Vm
    autoPtr<volScalarField> directPhi_;
    autoPtr<volScalarField> directStaticPhi_;
    autoPtr<volScalarField> heartPhi_;

    //- Direct solve: explicit part C, unknown and implicit matrix M, solver
    //  of M + C and its true-residual tolerance
    autoPtr<leadFieldAdjoint> adjointPtr_;
    autoPtr<volScalarField> solvePhi_;
    autoPtr<volScalarField> solveHeartPhi_;
    tmp<fvScalarMatrix> directM_;
    autoPtr<conductorLinearSolve> directSolverPtr_;
    scalar directResidualTolerance_;

    autoPtr<OFstream> outputPtr_;

    label sampleCount_;
    scalar exactScale_;

    //- Per quantity: norms per electrode and of the per-sample maximum
    List<List<errorNorms>> electrodeNorms_;
    List<errorNorms> maxNorms_;
    errorNorms relativeGapNorms_;

    //- phiStatic regions: all, heart, torso, interfaceBand, surface
    static const wordList fieldRegionNames_;
    List<FixedList<scalar, 3>> fieldErrors_;

    bool summaryWritten_;

    static const wordList quantityNames_;

    //- Build the channels and the reference at the first sample
    void initialise();

    //- Exact potential at p and time t, gauged; zone as referencePhi
    scalar exactPhi
    (
        const point& p,
        const scalar t,
        const label zone = -1
    ) const;

    //- Direct forward solve on heart Vm into phi, sampled in the electrode
    //  cells
    void solveDirect
    (
        const volScalarField& Vm,
        volScalarField& phi,
        scalarField& values,
        const volScalarField* extraSource = nullptr
    );

    //- Error of the directStatic field against the exact potential at t
    void recordFieldError(const scalar t);

    void writeSummary();


protected:

    //- True once the channels and the reference are built (first sample)
    bool initialised() const
    {
        return leadFieldPtr_ != nullptr;
    }

    //- The channels and conductor of the ECG domain (once initialised)
    const leadFieldECG& leadField() const
    {
        return *leadFieldPtr_;
    }

    //- Base-mesh cells of the heart, the interface band and the surface
    boolList heartCells_;
    boolList interfaceBand_;
    boolList surfaceCells_;


    // Reference hooks

        //- Name of the reference in the summary and the log
        virtual word referenceName() const = 0;

        //- Check the conductor against the reference and set its parameters
        virtual void initialiseReference(const leadFieldConductor& lfc) = 0;

        //- Exact heart Vm at p and time t
        virtual scalar exactVm(const point& p, const scalar t) const = 0;

        //- Exact potential at p and time t, not gauged; zone from cellZone(),
        //  or -1 for the zone containing p
        virtual scalar referencePhi
        (
            const point& p,
            const scalar t,
            const label zone
        ) const = 0;

        //- Zone of base cell cellI passed to referencePhi (-1: none)
        virtual label cellZone(const label) const
        {
            return -1;
        }

        //- Extra source of both static channels at t, or null
        virtual tmp<volScalarField> staticSource
        (
            const volScalarField&,
            const scalar,
            scalarField&
        ) const
        {
            return nullptr;
        }

        //- Reference parameters appended to the log line
        virtual void reportParameters(Ostream&) const
        {}

        //- Reference parameters in the summary header
        virtual void writeParameters(Ostream&) const
        {}


public:

    leadFieldECGVerifierBase
    (
        const electroStateProvider& stateProvider,
        const word& domainName,
        const wordList& electrodeNames,
        const List<vector>& electrodePositions
    );

    leadFieldECGVerifierBase(const leadFieldECGVerifierBase&) = delete;
    void operator=(const leadFieldECGVerifierBase&) = delete;

    virtual ~leadFieldECGVerifierBase() = default;

    virtual Requirements requirements() const override;

    virtual void record(const List<scalar>& numericValues) override;

    virtual void end() override;
};

} // End namespace Foam

#endif

// ************************************************************************* //
