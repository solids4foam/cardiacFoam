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
    Foam::activeTensionModel

Description
    Virtual base class for active tension models that couple
    electrophysiology to mechanical contraction.

Author
    Simao Nieto de Castro, UCD.

SourceFiles
    activeTensionModel.C
\*---------------------------------------------------------------------------*/

#ifndef activeTensionModel_H
#define activeTensionModel_H

#include "activeTensionIO.H"
#include "electromechanicalSignalProvider.H"

#include "OFstream.H"
#include "PtrList.H"
#include "Switch.H"
#include "autoPtr.H"
#include "dictionary.H"
#include "error.H"
#include "label.H"
#include "runTimeSelectionTables.H"
#include "cellComponent.H"
#include "scalarField.H"
#include "volFields.H"
#include "wordList.H"

namespace Foam
{

class activeTensionModel
:
    public cellComponent
{
protected:

    const dictionary& dict_;
    const label nIntegrationPoints_;

    // Optional pointer to coupling signal provider (typically ionicModel or adapter)
    const ElectromechanicalSignalProvider* providerPtr_;

    //- Drive signal of the current integration point, read by derivatives()
    scalar currentDriveSignal_;

    //- Fibre stretch of each integration point at the last accepted step;
    //  1 for models that do not use the stretch
    scalarField prevLambda_;

    //- Time at start of current timestep (set by base before loop)
    scalar currentT_;

    //- Timestep size (set by base before loop)
    scalar currentDt_;

    wordList debugVarNames_;
    wordList exportVarNames_;

    // I/O plan caches (mutable: populated lazily on first use)
    mutable activeTensionIO::FullPlanCache    fullWritePlanCache_;
    mutable activeTensionIO::SelectedMapCache writeSelectedPlanCache_;
    mutable activeTensionIO::SelectedMapCache exportSelectedPlanCache_;
    mutable activeTensionIO::SelectedMapCache debugSelectedPlanCache_;
    mutable activeTensionIO::ExportedNamesCache exportedNamesCache_;
    mutable activeTensionIO::ExportedNamesCache debugNamesCache_;

    //- True when the restart file of this model carries the previous stretch
    //  of each integration point after its states
    virtual bool storesStretch() const
    {
        return false;
    }

    //- Read the restart file of the model into states (and prevLambda_ when
    //  storesStretch()); false when the file does not exist
    bool readStateFile(const fvMesh& mesh, PtrList<scalarField>& states);

    //- Write the restart file of the model
    void writeStateFile
    (
        const fvMesh& mesh,
        const PtrList<scalarField>& states
    ) const;

    //- Overwrite values[i] by the entry names[i] of the sub-dictionary key
    //  of dict; false when dict has no such sub-dictionary
    static bool readOverrides
    (
        const dictionary& dict,
        const word& key,
        const char* const* names,
        const label n,
        scalar* values
    )
    {
        if (!dict.found(key))
        {
            return false;
        }
        const dictionary& overrides = dict.subDict(key);
        for (label i = 0; i < n; ++i)
        {
            const word name(names[i]);
            if (overrides.found(name))
            {
                values[i] = overrides.get<scalar>(name);
            }
        }
        return true;
    }

    // ---- Optional metadata hooks for generic I/O ----
    // Derived classes override these to enable base-class write/export/debug.

    virtual const PtrList<scalarField>* ioStatesPtr() const
    {
        return nullptr;
    }

    virtual const PtrList<scalarField>* ioAlgebraicPtr() const
    {
        return nullptr;
    }

    virtual const PtrList<scalarField>* ioRatesPtr() const
    {
        return nullptr;
    }

    virtual const scalarField* ioConstantsPtr() const
    {
        return nullptr;
    }

public:
        const dictionary& dict() const { return dict_; }

        // The optional exchanges with the ionic model selected by the
        // dictionary: troponinFeedback selects the troponin binding rate.
        couplingSignalSet selectedExchanges() const;

        // Optional capability for local ODE assembly.
        scalar previousStretch(label i) const { return prevLambda_[i]; }

        //- State whose rate is the troponin binding rate of a mounted cell
        //  system, or -1 when the model has none
        virtual label troponinStateIndex() const
        {
            return -1;
        }

        //- Algebraic holding the troponin binding rate, in the model's time
        //  unit, of a model whose binding rate is not one state's rate, or -1
        virtual label troponinRateAlgebraicIndex() const
        {
            return -1;
        }

        //- Signals published by the rates of a mounted component
        couplingSignalSet tensionRateSignals() const
        {
            couplingSignalSet signals =
                couplingSignalBit(CouplingSignal::ACTIVE_TENSION);
            if (troponinStateIndex() >= 0 || troponinRateAlgebraicIndex() >= 0)
            {
                signals |=
                    couplingSignalBit(CouplingSignal::TROPONIN_BINDING_RATE);
            }
            return signals;
        }

        //- Publish the troponin binding rate from the model's rates, or from
        //  its algebraics times scale, the model's time unit per ms
        void publishTroponinRate
        (
            const scalar* rates,
            cellSignals& stage,
            const scalar* algebraics = nullptr,
            const scalar scale = 1
        ) const
        {
            const label stateI = troponinStateIndex();
            const label algebraicI = troponinRateAlgebraicIndex();
            if (stateI >= 0)
            {
                stage[CouplingSignal::TROPONIN_BINDING_RATE] = rates[stateI];
            }
            else if (algebraics && algebraicI >= 0)
            {
                stage[CouplingSignal::TROPONIN_BINDING_RATE] =
                    scale*algebraics[algebraicI];
            }
        }
        virtual void acceptReaction
        (
            label, scalar, const cellOdeInputs&, const cellSignals&
        )
        {
            NotImplemented;
        }
        const dictionary& cellSettings() const override { return dict_; }
        //- An OpenFOAM ODE solver; the batched models select their own
        cellOdeMethods::method cellMethod() const override
        {
            return cellOdeMethods::adaptive;
        }
        word cellName() const override { return type(); }


    //- State vector of every integration point, or nullptr
    const PtrList<scalarField>* states() const
    {
        return ioStatesPtr();
    }

    //- Overwrite the state vector of every integration point; false when
    //  the model does not expose its states
    virtual bool setStates(const UList<scalarField>& states);

    virtual bool supportsRestartState() const
    {
        return false;
    }

    virtual bool readRestartState(const fvMesh&)
    {
        return false;
    }

    virtual void writeRestartState(const fvMesh&) const
    {}

    //- Evaluate the restarted states at the fibre stretch lambda of each
    //  integration point
    virtual void refreshRestartState(const fvMesh&, const scalarField& lambda)
    {}

    virtual bool restartTension(scalarField&) const
    {
        return false;
    }

protected:

    virtual label ioNumConstants() const
    {
        return 0;
    }

    virtual const char* const* ioConstantNames() const
    {
        return nullptr;
    }

    virtual const char* const* ioStateNames() const
    {
        return nullptr;
    }

    virtual label ioNumStates() const
    {
        return 0;
    }

    virtual const char* const* ioAlgebraicNames() const
    {
        return nullptr;
    }

    virtual label ioNumAlgebraic() const
    {
        return 0;
    }

    bool hasIOMetadata() const
    {
        return ioStateNames() != nullptr && ioNumStates() > 0;
    }


public:

    TypeName("activeTensionModel");

    // Runtime selection table
    declareRunTimeSelectionTable
    (
        autoPtr,
        activeTensionModel,
        dictionary,
        (const dictionary& dict, const label nIntegrationPoints),
        (dict, nIntegrationPoints)
    );

    // Construct from dictionary
    activeTensionModel(const dictionary& dict, const label nIntegrationPoints)
    :
        dict_(dict),
        nIntegrationPoints_(nIntegrationPoints),
        providerPtr_(nullptr),
        currentDriveSignal_(0.0),
        prevLambda_(nIntegrationPoints, 1.0),
        currentT_(0.0),
        currentDt_(0.0)
    {
        if (dict_.found("outputVariables"))
        {
            const dictionary& outDict = dict_.subDict("outputVariables");

            if (outDict.found("export"))
            {
                outDict.lookup("export") >> exportVarNames_;
            }

            if (outDict.found("debug"))
            {
                outDict.lookup("debug") >> debugVarNames_;
            }
        }
    }

    virtual ~activeTensionModel() = default;

    // Factory selector
    static autoPtr<activeTensionModel> New
    (
        const dictionary& dict,
        const label nIntegrationPoints
    );

    // Requirements declared by derived models
    struct Requirements
    {
        bool needVm      = false;
        bool needCai     = false;
        bool needsLambda = false;
    };

    // Derived models declare their required inputs
    virtual Requirements requirements() const = 0;

    // Attach provider (call once from solver/harness)
    virtual void setElectromechanicalSignalProvider
    (
        const ElectromechanicalSignalProvider& p
    )
    {
        providerPtr_ = &p;
    }

    // Validate that the provider satisfies requirements (call once after wiring)
    virtual void validateProvider() const;

    // Convenience accessors for derived classes (fail-fast + clear errors)
    inline const ElectromechanicalSignalProvider& provider() const
    {
        if (!providerPtr_)
        {
            FatalErrorInFunction
                << "ElectromechanicalSignalProvider not set. "
                << "Call setElectromechanicalSignalProvider(...) before correct()."
                << abort(FatalError);
        }
        return *providerPtr_;
    }

    label nIntegrationPoints() const
    {
        return nIntegrationPoints_;
    }

    wordList constantVariableNames() const
    {
        const label nConstants = ioNumConstants();
        if (nConstants <= 0)
        {
            return wordList();
        }

        const char* const* names = ioConstantNames();
        if (!names)
        {
            return wordList();
        }

        wordList result(nConstants);
        for (label i = 0; i < nConstants; ++i)
        {
            result[i] = word(names[i]);
        }
        return result;
    }

    scalarField constantVariableValues() const
    {
        const auto* constantsPtr = ioConstantsPtr();
        if (!constantsPtr)
        {
            return scalarField();
        }

        return *constantsPtr;
    }

    wordList stateVariableNames() const
    {
        if (!hasIOMetadata())
        {
            return wordList();
        }

        const label nStates = ioNumStates();
        if (nStates <= 0)
        {
            return wordList();
        }

        const char* const* names = ioStateNames();
        if (!names)
        {
            return wordList();
        }

        wordList result(nStates);
        for (label i = 0; i < nStates; ++i)
        {
            result[i] = word(names[i]);
        }
        return result;
    }

    scalarField stateVariableValues(const label integrationPtI = 0) const
    {
        const auto* statesPtr = ioStatesPtr();
        if (!statesPtr || statesPtr->empty())
        {
            return scalarField();
        }

        if (integrationPtI < 0 || integrationPtI >= statesPtr->size())
        {
            FatalErrorInFunction
                << "Requested integration point " << integrationPtI
                << " but valid range is [0, " << (statesPtr->size() - 1)
                << "]." << exit(FatalError);
        }

        return (*statesPtr)[integrationPtI];
    }

    wordList algebraicVariableNames() const
    {
        const label nAlg = ioNumAlgebraic();
        if (nAlg <= 0)
        {
            return wordList();
        }

        const char* const* names = ioAlgebraicNames();
        if (!names)
        {
            return wordList();
        }

        wordList result(nAlg);
        for (label i = 0; i < nAlg; ++i)
        {
            result[i] = word(names[i]);
        }
        return result;
    }

    wordList rateVariableNames() const
    {
        const label nStates = ioNumStates();
        if (nStates <= 0)
        {
            return wordList();
        }

        const char* const* names = ioStateNames();
        if (!names)
        {
            return wordList();
        }

        wordList result(nStates);
        for (label i = 0; i < nStates; ++i)
        {
            result[i] = word("RATES_") + word(names[i]);
        }
        return result;
    }

    scalarField rateVariableValues(const label integrationPtI = 0) const
    {
        const auto* ratesPtr = ioRatesPtr();
        if (!ratesPtr || ratesPtr->empty())
        {
            return scalarField();
        }

        if (integrationPtI < 0 || integrationPtI >= ratesPtr->size())
        {
            FatalErrorInFunction
                << "Requested integration point " << integrationPtI
                << " but valid range is [0, " << (ratesPtr->size() - 1)
                << "]." << exit(FatalError);
        }

        return (*ratesPtr)[integrationPtI];
    }

    // Return names of variables to export (filtered against available names)
    virtual wordList exportedFieldNames() const
    {
        if (!exportVarNames_.size())
            return wordList();

        if (!hasIOMetadata())
            return exportVarNames_;

        return activeTensionIO::exportedFieldNamesRef
        (
            exportVarNames_,
            ioStateNames(), ioNumStates(),
            ioAlgebraicNames(), ioNumAlgebraic(),
            exportedNamesCache_
        );
    }

    virtual wordList debugPrintedNames() const
    {
        if (!debugVarNames_.size())
            return wordList();

        if (!hasIOMetadata())
            return debugVarNames_;

        return activeTensionIO::exportedFieldNamesRef
        (
            debugVarNames_,
            ioStateNames(), ioNumStates(),
            ioAlgebraicNames(), ioNumAlgebraic(),
            debugNamesCache_
        );
    }

    //- Return the CouplingSignal this model reads as its drive input.
    //  Active-tension feedback accepts Vm or Cai.
    virtual CouplingSignal driveSignal() const = 0;

    //- Scale of the canonical coupling signal in this model's input unit;
    //  1.0 when the kernel converts the signal itself.
    virtual scalar driveSignalScaleFactor() const
    {
        return 1.0;
    }

    scalar scaledDriveSignal(const scalar value) const
    {
        return value * driveSignalScaleFactor();
    }

    //- Multiplier converting OpenFOAM time (seconds) into this model's own
    //  time unit, e.g. 1000 for a model formulated in ms.
    virtual scalar timeScaleFactor() const = 0;

    //- Convert an OpenFOAM time or interval into model time.
    scalar scaledTime(const scalar seconds) const
    {
        return seconds * timeScaleFactor();
    }

    //- Read the model-scaled coupling signal.
    scalar coupledDriveSignal(const label integrationPtI) const
    {
        return scaledDriveSignal
        (
            provider().signal(integrationPtI, driveSignal())
        );
    }

    //- Advance the ODE of cell i over one step and write Ta; driveVal is the
    //  coupling signal in the model's input units, lambda the fibre stretch
    virtual void solveAtPoint
    (
        label i,
        scalar driveVal,
        scalar lambda,
        scalar& Ta
    ) = 0;

    //- Base implementation: queries provider, loops over cells, calls solveAtPoint().
    //  Derived classes must NOT override this.
    virtual void calculateTension
    (
        const scalar t,
        const scalar dt,
        const scalarField& lambda,
        scalarField& Ta
    );

    virtual void derivatives
    (
        const scalar t,
        const scalarField& y,
        scalarField& dydt
    ) const = 0;

    // Write header for single-cell CSV output
    virtual void writeHeader(OFstream& os) const;

    // Write one data row for single-cell CSV output (integration point 0)
    virtual void write(const scalar t, OFstream& os) const;

    // Export state fields to volScalarField output list
    virtual void exportStates(PtrList<volScalarField>& outFields);

    // Print debug fields for a given integration point
    virtual void debugPrintFields
    (
        label cellI,
        scalar t1,
        scalar t2,
        scalar step
    ) const;

};

} // End namespace Foam

#endif
