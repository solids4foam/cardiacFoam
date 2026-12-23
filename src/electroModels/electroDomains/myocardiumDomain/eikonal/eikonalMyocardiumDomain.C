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

#include "eikonalMyocardiumDomain.H"
#include "electroDictionaries.H"
#include "mappedCellFieldIO.H"
#include "addToRunTimeSelectionTable.H"
#include "error.H"
#include "Switch.H"
#include "fixedValueFvPatchFields.H"
#include "conductivityFieldIO.H"
#include "compositeIonicModel.H"
#include "eikonalVerificationModel.H"
#include "zeroGradientFvPatchFields.H"
#include "sealedWallPolicy.H"
#include "eikonalSnes.H"


namespace Foam
{

namespace
{

// activationTime takes its boundary conditions from 0/activationTime
void checkVerificationBoundaryTypes
(
    const volScalarField& activationTime,
    const eikonalVerificationModel& verifier
)
{
    const volScalarField::Boundary& boundary = activationTime.boundaryField();

    forAll(boundary, patchI)
    {
        const fvPatchScalarField& patchField = boundary[patchI];

        if
        (
            patchField.empty()
         || patchField.type() == "empty"
         || patchField.patch().coupled()
         || !verifier.imposesExactValue(patchField.patch())
        )
        {
            continue;
        }

        if (!patchField.fixesValue())
        {
            FatalErrorInFunction
                << "Manufactured-solution verification is active, but patch '"
                << patchField.patch().name() << "' of activationTime is of "
                << "type '" << patchField.type() << "', which does not fix "
                << "its value." << nl
                << "The verifier imposes the exact solution on the boundary; "
                << "a non-Dirichlet patch discards it and the reported error "
                << "norms become meaningless." << nl
                << "Set this patch to fixedValue in 0/activationTime."
                << exit(FatalError);
        }
    }
}


} // End anonymous namespace


tmp<volTensorField> eikonalMyocardiumDomain::initialiseConductivity() const
{
    return readConductivityField
    (
        mesh(),
        supportMesh_,
        meshSubsetPtr_.valid() ? &meshSubsetPtr_() : nullptr,
        myocardiumDict_,
        conductivityFieldSpec
        {
            "Conductivity",
            "conductivity",
            "conductivity"
        }
    );
}


tmp<volScalarField> eikonalMyocardiumDomain::initialiseC0() const
{
    const dimensionSet dimC0(dimless/sqrt(dimTime));

    tmp<volScalarField> tc0
    (
        new volScalarField
        (
            IOobject
            (
                "c0",
                mesh().time().timeName(),
                mesh(),
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            mesh(),
            singleC0Ptr_ ? *singleC0Ptr_ : dimensionedScalar(dimC0, Zero),
            "zeroGradient"
        )
    );

    if (singleC0Ptr_)
    {
        return tc0;
    }

    const dictionary& blocksDict = myocardiumDict_.subDict("c0");
    const wordList names(compositeIonicModel::blockNames(blocksDict));

    scalarList values(names.size());
    forAll(names, k)
    {
        values[k] =
            dimensionedScalar
            (
                "value", dimC0, blocksDict.subDict(names[k])
            ).value();
    }

    // The zones and range fields are those of the support mesh
    labelList blockOf
    (
        compositeIonicModel::cellBlocks(supportMesh_, blocksDict, names)
    );
    if (const labelUList* cellsPtr = subsetCellMapPtr())
    {
        blockOf = labelList(blockOf, *cellsPtr);
    }
    compositeIonicModel::checkAllAssigned(blockOf, blocksDict);

    volScalarField& c0 = tc0.ref();
    forAll(blockOf, cellI)
    {
        c0[cellI] = values[blockOf[cellI]];
    }
    c0.correctBoundaryConditions();

    return tc0;
}


addNamedToRunTimeSelectionTable
(
    myocardiumDomainInterface,
    eikonalMyocardiumDomain,
    dictionary,
    eikonal
);


eikonalMyocardiumDomain::eikonalMyocardiumDomain
(
    const fvMesh& supportMesh,
    const electroDictionaries& dicts
)
:
    meshSubsetPtr_(createMyocardiumMeshSubset(supportMesh, dicts.myocardium())),
    supportMesh_(supportMesh),
    activationTime_
    (
        IOobject
        (
            "activationTime",
            resolveMyocardiumMesh(supportMesh_, meshSubsetPtr_).time().timeName(),
            resolveMyocardiumMesh(supportMesh_, meshSubsetPtr_),
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        resolveMyocardiumMesh(supportMesh_, meshSubsetPtr_)
    ),
    sourceField_
    (
        IOobject
        (
            "externalStimulusCurrent",
            resolveMyocardiumMesh(supportMesh_, meshSubsetPtr_).time().timeName(),
            resolveMyocardiumMesh(supportMesh_, meshSubsetPtr_),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        resolveMyocardiumMesh(supportMesh_, meshSubsetPtr_),
        dimensionedScalar("zero", dimCurrent/dimVolume, 0.0),
        "zeroGradient"
    ),
    myocardiumDict_(dicts.myocardium()),
    chi_("chi", dimArea/dimVolume, myocardiumDict_),
    Cm_("cm", dimCurrent*dimTime/(dimVoltage*dimArea), myocardiumDict_),
    conductivity_(initialiseConductivity()),
    M_("M", conductivity_/(chi_*Cm_)),
    singleC0Ptr_
    (
        myocardiumDict_.isDict("c0")
      ? nullptr
      : new dimensionedScalar("c0", myocardiumDict_)
    ),
    c0_(initialiseC0()),
    eikonalAdvectionDiffusionApproach_
    (
        myocardiumDict_.lookup("eikonalAdvectionDiffusionApproach")
    ),
    conormalStabilisation_
    (
        myocardiumDict_.lookupOrDefault<Switch>("eikonalConormalStabilisation", false)
    ),
    useGraphPrePopulation_
    (
        myocardiumDict_.lookupOrDefault<Switch>("useGraphPrePopulation", true)
    ),
    sealedHeartBoundary_
    (
        myocardiumDict_.get<Switch>("sealedHeartBoundary")
    ),
    equation_
    (
        activationTime_,
        M_,
        c0_,
        eikonalAdvectionDiffusionApproach_,
        conormalStabilisation_,
        sealedHeartBoundary_
    ),
    seeds_(activationTime_, myocardiumDict_),
    verificationModelPtr_(),
    solved_(false)
{
    sealedWallPolicy::publish(activationTime_, sealedHeartBoundary_);
    if (sealedHeartBoundary_)
    {
        // The sealed walls are conormal: n.M grad(activationTime) = 0
        sealedWallPolicy::publishConormals(activationTime_, M_);
    }

    verificationModelPtr_ =
        eikonalVerificationModel::New
        (
            myocardiumDict_,
            dicts.conductionSystemPtr()
          ? *dicts.conductionSystemPtr()
          : dictionary::null,
            mesh(),
            conductivity_,
            chi_,
            Cm_,
            singleC0Ptr_.get(),
            eikonalAdvectionDiffusionApproach_
        );

    if (conormalStabilisation_ && !eikonalAdvectionDiffusionApproach_)
    {
        FatalIOErrorInFunction(myocardiumDict_)
            << "eikonalConormalStabilisation needs "
            << "eikonalAdvectionDiffusionApproach true."
            << exit(FatalIOError);
    }

    if (verificationModelPtr_)
    {
        checkVerificationBoundaryTypes(activationTime_, verificationModelPtr_());
    }
}


eikonalMyocardiumDomain::~eikonalMyocardiumDomain() = default;


void eikonalMyocardiumDomain::picard
(
    const volScalarField& S,
    const bool release,
    label& sweep
)
{
    tmp<fvScalarMatrix> tEqn = equation_.assemble(S);
    fvScalarMatrix& eqn = tEqn.ref();

    if (release && sweep > 0)
    {
        seeds_.release(eqn);
    }
    ++sweep;

    eqn.relax();
    seeds_.hold(eqn);
    equation_.solve(eqn);
}


void eikonalMyocardiumDomain::newton(const volScalarField& S)
{
#ifdef USE_PETSC
    if (!equation_.advection())
    {
        FatalErrorInFunction
            << "eikonalNonlinearSolver newton needs "
            << "eikonalAdvectionDiffusionApproach true" << exit(FatalError);
    }

    const label nPicard =
        myocardiumDict_.lookupOrDefault<label>
        (
            "eikonalNewtonPicardIterations", 1
        );
    label sweep = 0;
    for (label i = 0; i < nPicard; ++i)
    {
        picard(S, false, sweep);
    }

    eikonalSnes snes
    (
        activationTime_,
        [&]() -> tmp<fvScalarMatrix>
        {
            tmp<fvScalarMatrix> tEqn = equation_.assemble(S);
            seeds_.hold(tEqn.ref());
            return tEqn;
        }
    );

    snes.solve();
#else
    (void)S;
    FatalErrorInFunction
        << "eikonalNonlinearSolver newton needs cardiacFoam built with "
        << "PETSc (PETSC_DIR set)" << exit(FatalError);
#endif
}


void eikonalMyocardiumDomain::advance
(
    scalar t0,
    scalar dt,
    pimpleControl* pimplePtr
)
{
    (void)t0;
    (void)dt;

    if (solved_)
    {
        return;
    }
    solved_ = true;

    seeds_.setBoxes();

    if (verificationModelPtr_.valid())
    {
        verificationModelPtr_->applyConstraints(activationTime_);
    }

    seeds_.collect();
    seeds_.warnUnconstrainedRegions();

    if (useGraphPrePopulation_) seeds_.prePopulate(M_, c0_);

    tmp<volScalarField> tSmms;
    if (verificationModelPtr_.valid() && verificationModelPtr_->enabled())
    {
        tSmms = verificationModelPtr_->sourceTerm();
    }
    else
    {
        tSmms.reset
        (
            new volScalarField
            (
                IOobject
                (
                    "Smms",
                    mesh().time().timeName(),
                    mesh(),
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                mesh(),
                dimensionedScalar("Smms", dimless, 0.0)
            )
        );
    }
    const volScalarField& Smms = tSmms();

    const word nonlinearSolver
    (
        myocardiumDict_.lookupOrDefault<word>("eikonalNonlinearSolver", "picard")
    );
    const bool firstArrivalSeeds =
        !(verificationModelPtr_.valid() && verificationModelPtr_->enabled())
     || verificationModelPtr_->releasesSeeds();

    const bool releaseSeeds = nonlinearSolver == "picard" && firstArrivalSeeds;

    if
    (
        releaseSeeds
     && gMax(seeds_.times()) > gMin(seeds_.times())
     && (!pimplePtr || pimplePtr->nCorrPIMPLE() < 2)
    )
    {
        WarningInFunction
            << "A single solve holds every activation seed at its time: first "
            << "arrival releases seeds from the second outer iteration, which "
            << "needs PIMPLE nOuterCorrectors of at least 2." << endl;
    }

    equation_.beginStep();

    if (nonlinearSolver == "newton")
    {
#ifdef USE_PETSC
        if (equation_.advection() && firstArrivalSeeds)
        {
            WarningInFunction
                << "eikonalNonlinearSolver newton keeps the seeds held "
                << "throughout (no first-arrival release)" << endl;
        }
#endif
        newton(Smms);
    }
    else if (nonlinearSolver != "picard")
    {
        FatalErrorInFunction
            << "eikonalNonlinearSolver " << nonlinearSolver
            << " is not picard or newton" << exit(FatalError);
    }
    else
    {
        label sweep = 0;
        if (pimplePtr)
        {
            while (pimplePtr->loop())
            {
                picard(Smms, releaseSeeds, sweep);
            }
        }
        else
        {
            picard(Smms, releaseSeeds, sweep);
        }
    }

    seeds_.report();

    if (equation_.advection())
    {
        equation_.reportPeclet();
    }
}


const volScalarField& eikonalMyocardiumDomain::Vm() const
{
    FatalErrorInFunction
        << "The eikonal myocardium solves activation times only and has no "
        << "membrane potential." << exit(FatalError);

    return activationTime_;
}


volScalarField& eikonalMyocardiumDomain::VmRef()
{
    (void)Vm();
    return activationTime_;
}


scalar eikonalMyocardiumDomain::suggestExplicitDeltaT(scalar maxCo) const
{
    (void)maxCo;
    return 1.0;
}


bool eikonalMyocardiumDomain::applyModelTimeControls(Time& runTime)
{
    InfoInFunction << "Setting deltaT and endTime to 1.0" << endl;
    runTime.setDeltaT(1.0);
    runTime.setEndTime(runTime.deltaT());
    return true;
}


bool eikonalMyocardiumDomain::shouldPostProcess() const
{
    return
        verificationModelPtr_.valid()
     && verificationModelPtr_->shouldPostProcess();
}


void eikonalMyocardiumDomain::postProcess()
{
    if (verificationModelPtr_.valid())
    {
        verificationModelPtr_->postProcess(activationTime_);
    }
}


void eikonalMyocardiumDomain::writeField(const volScalarField& field) const
{
    if (meshSubsetPtr_.valid() && meshSubsetPtr_->hasSubMesh())
    {
        writeMappedCellField(field, supportMesh_, meshSubsetPtr_->cellMap());
        return;
    }

    field.write();
}


void eikonalMyocardiumDomain::write()
{
    writeField(activationTime_);
}

} // End namespace Foam

// ************************************************************************* //
