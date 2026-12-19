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

#include "activeTensionModel.H"
#include "restartStateIO.H"

namespace Foam
{

defineTypeNameAndDebug(activeTensionModel, 0);
defineRunTimeSelectionTable(activeTensionModel, dictionary);

autoPtr<activeTensionModel> activeTensionModel::New
(
    const dictionary& dict,
    const label nIntegrationPoints
)
{
    const word modelType(dict.lookup("activeTensionModel"));


    auto cstrIter = dictionaryConstructorTablePtr_->find(modelType);

    if (!cstrIter.found())
    {
        FatalErrorInFunction
            << "Unknown activeTensionModel type: " << modelType << nl
            << "Valid activeTensionModel types are:" << nl
            << dictionaryConstructorTablePtr_->sortedToc()
            << abort(FatalError);
    }

    return autoPtr<activeTensionModel>(cstrIter()(dict, nIntegrationPoints));
}


void activeTensionModel::validateProvider() const
{
    const Requirements req = requirements();

    const bool needsAny = req.needVm || req.needCai;

    if (needsAny && !providerPtr_)
    {
        FatalErrorInFunction
            << "Active tension model requires coupling signals, "
            << "but ElectromechanicalSignalProvider was not set."
            << abort(FatalError);
    }

    if (!providerPtr_) return;

    const ElectromechanicalSignalProvider& p = *providerPtr_;
    if (!p.supportsCellExecution(isBatched()))
    {
        FatalErrorInFunction
            << "Select matching scalar or batched ionic and tension models for "
            << type() << exit(FatalError);
    }

    auto require = [&](const CouplingSignal s, const char* name)
    {
        if (!p.hasSignal(s))
        {
            FatalErrorInFunction
                << "Active tension model requires signal '" << name << "' "
                << "but provider does not supply it."
                << abort(FatalError);
        }
    };

    if (req.needVm)  require(CouplingSignal::VM,  "Vm");
    if (req.needCai) require(CouplingSignal::CAI, "Cai");
}


couplingSignalSet activeTensionModel::selectedExchanges() const
{
    return
        dict_.lookupOrDefault<Switch>("troponinFeedback", false)
      ? couplingSignalBit(CouplingSignal::TROPONIN_BINDING_RATE)
      : couplingSignalSet(0);
}


void activeTensionModel::writeHeader(OFstream& os) const
{
    if (!hasIOMetadata())
    {
        FatalErrorInFunction
            << "I/O metadata not available for activeTensionModel "
            << typeName
            << ". Override writeHeader() or provide io* hooks."
            << exit(FatalError);
    }

    const wordList names = exportedFieldNames();

    if (!names.empty())
    {
        activeTensionIO::writeSelectedHeader(os, names);
    }
    else
    {
        activeTensionIO::writeHeader
        (
            os,
            ioStateNames(), ioNumStates(),
            ioAlgebraicNames(), ioNumAlgebraic(),
            fullWritePlanCache_
        );
    }
}


void activeTensionModel::write(const scalar t, OFstream& os) const
{
    if (!hasIOMetadata())
    {
        FatalErrorInFunction
            << "I/O metadata not available for activeTensionModel "
            << typeName
            << ". Override write() or provide io* hooks."
            << exit(FatalError);
    }

    const auto* statesPtr = ioStatesPtr();
    const auto* algPtr    = ioAlgebraicPtr();
    const auto* ratesPtr  = ioRatesPtr();

    if (!statesPtr || !algPtr || !ratesPtr)
    {
        FatalErrorInFunction
            << "I/O storage pointers not available for activeTensionModel "
            << typeName
            << ". Override write() or provide io* hooks."
            << exit(FatalError);
    }

    const wordList names = exportedFieldNames();

    if (!names.empty())
    {
        activeTensionIO::writeSelected
        (
            t, os,
            *statesPtr, *algPtr,
            names,
            ioStateNames(), ioNumStates(),
            ioAlgebraicNames(), ioNumAlgebraic(),
            writeSelectedPlanCache_,
            *ratesPtr
        );
    }
    else
    {
        activeTensionIO::write(t, os, *statesPtr, *algPtr, *ratesPtr);
    }
}


void activeTensionModel::exportStates(PtrList<volScalarField>& outFields)
{
    if (!hasIOMetadata())
    {
        FatalErrorInFunction
            << "I/O metadata not available for activeTensionModel "
            << typeName
            << ". Override exportStates() or provide io* hooks."
            << exit(FatalError);
    }

    const auto* statesPtr = ioStatesPtr();
    const auto* algPtr    = ioAlgebraicPtr();
    const auto* ratesPtr  = ioRatesPtr();

    if (!statesPtr || !algPtr || !ratesPtr)
    {
        FatalErrorInFunction
            << "I/O storage pointers not available for activeTensionModel "
            << typeName
            << ". Override exportStates() or provide io* hooks."
            << exit(FatalError);
    }

    activeTensionIO::exportStateFields
    (
        *statesPtr, *algPtr, *ratesPtr,
        exportedFieldNames(),
        ioStateNames(), ioNumStates(),
        ioAlgebraicNames(), ioNumAlgebraic(),
        exportSelectedPlanCache_,
        outFields
    );
}


void activeTensionModel::debugPrintFields
(
    label cellI,
    scalar t1,
    scalar t2,
    scalar step
) const
{
    if (!hasIOMetadata())
    {
        FatalErrorInFunction
            << "I/O metadata not available for activeTensionModel "
            << typeName
            << ". Override debugPrintFields() or provide io* hooks."
            << exit(FatalError);
    }

    const auto* statesPtr = ioStatesPtr();
    const auto* algPtr    = ioAlgebraicPtr();
    const auto* ratesPtr  = ioRatesPtr();

    if (!statesPtr || !algPtr || !ratesPtr)
    {
        FatalErrorInFunction
            << "I/O storage pointers not available for activeTensionModel "
            << typeName
            << ". Override debugPrintFields() or provide io* hooks."
            << exit(FatalError);
    }

    activeTensionIO::debugPrintFields
    (
        *statesPtr, *algPtr, *ratesPtr,
        debugPrintedNames(),
        ioStateNames(), ioNumStates(),
        ioAlgebraicNames(), ioNumAlgebraic(),
        debugSelectedPlanCache_,
        cellI, t1, t2, step
    );
}

bool activeTensionModel::readStateFile
(
    const fvMesh& mesh,
    PtrList<scalarField>& states
)
{
    if (!storesStretch())
    {
        return restartStateIO::readStates(mesh, type(), ioNumStates(), states);
    }

    const label nStates = ioNumStates();
    PtrList<scalarField> rows(states.size());
    forAll(rows, i)
    {
        rows.set(i, new scalarField(nStates + 1, 0.0));
    }
    if (!restartStateIO::readStates(mesh, type(), nStates + 1, rows))
    {
        return false;
    }
    forAll(rows, i)
    {
        for (label j = 0; j < nStates; ++j)
        {
            states[i][j] = rows[i][j];
        }
        prevLambda_[i] = rows[i][nStates];
    }
    return true;
}


void activeTensionModel::writeStateFile
(
    const fvMesh& mesh,
    const PtrList<scalarField>& states
) const
{
    if (!storesStretch())
    {
        restartStateIO::writeStates(mesh, type(), ioNumStates(), states);
        return;
    }

    const label nStates = ioNumStates();
    PtrList<scalarField> rows(states.size());
    forAll(rows, i)
    {
        rows.set(i, new scalarField(nStates + 1, 0.0));
        for (label j = 0; j < nStates; ++j)
        {
            rows[i][j] = states[i][j];
        }
        rows[i][nStates] = prevLambda_[i];
    }
    restartStateIO::writeStates(mesh, type(), nStates + 1, rows);
}


bool activeTensionModel::setStates(const UList<scalarField>& states)
{
    PtrList<scalarField>* statesPtr =
        const_cast<PtrList<scalarField>*>(ioStatesPtr());

    if (!statesPtr || statesPtr->size() != states.size())
    {
        return false;
    }

    forAll(states, i)
    {
        (*statesPtr)[i] = states[i];
    }

    return true;
}


void activeTensionModel::calculateTension
(
    const scalar t,
    const scalar dt,
    const scalarField& lambda,
    scalarField& Ta
)
{
    if (Ta.size() != nIntegrationPoints_)
    {
        FatalErrorInFunction
            << "Ta.size() (" << Ta.size()
            << ") != nIntegrationPoints (" << nIntegrationPoints_ << ")"
            << abort(FatalError);
    }

    currentT_  = t;
    currentDt_ = dt;

    forAll(Ta, i)
    {
        currentDriveSignal_ = coupledDriveSignal(i);
        solveAtPoint(i, currentDriveSignal_, lambda[i], Ta[i]);
    }
}

} // End namespace Foam
