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

#include "ionicModel.H"
#include "prePacingIO.H"
#include "activeTensionModel.H"
#include "cellModelAssembly.H"
#include "compositeIonicModel.H"
#include "IStringStream.H"
#include <cmath>
#include <fstream>

using namespace Foam;

namespace
{
// The checks prescribe the fibre stretch and its rate in every assembly.
const couplingSignalSet stretchSignals =
    couplingSignalBit(CouplingSignal::STRETCH)
  | couplingSignalBit(CouplingSignal::STRETCH_RATE);

cellOdeLayout stretched()
{
    cellOdeLayout layout;
    layout.prescribed = stretchSignals;
    return layout;
}

void mountCells
(
    ionicModel* ionic, activeTensionModel* tension, label count,
    const dictionary& dict, PtrList<cellIntegrationGroup>& groups,
    const ElectromechanicalSignalProvider* provider = nullptr
)
{
    std::vector<cellModelAssembly::mountedModel> members;
    if (ionic) members.push_back({ionic, nullptr});
    if (tension) members.push_back({tension, nullptr});
    cellModelAssembly::mount
    (
        members, count, dict, groups, stretchSignals,
        dict.lookupOrDefault<Switch>("troponinFeedback", false)
      ? couplingSignalBit(CouplingSignal::TROPONIN_BINDING_RATE)
      : couplingSignalSet(0),
        provider
    );
}

void check(scalar a, scalar b, scalar tol, const char* what)
{
    if (!std::isfinite(a) || !std::isfinite(b) || mag(a-b) > tol*(1+mag(b)))
    {
        FatalErrorInFunction << what << ": " << a << " vs " << b
            << " tolerance " << tol << exit(FatalError);
    }
}

void finite(scalar a, const char* what)
{
    if (!std::isfinite(a))
    {
        FatalErrorInFunction << what << " is not finite" << exit(FatalError);
    }
}

scalar acceptedTension(const activeTensionModel& model, label i)
{
    const label j = model.algebraicVariableNames().find("AV_Ta");
    if (j < 0) FatalErrorInFunction << "No AV_Ta in " << model.type() << exit(FatalError);
    return model.algebraicVariableValues(i)[j];
}

struct driver : ElectromechanicalSignalProvider
{
    bool hasSignal(CouplingSignal s) const override { return s == CouplingSignal::CAI; }
    scalar signal(label, CouplingSignal) const override { return 0.0007; }
};

void fixedSettings(dictionary& model, const word& method, label count = 0)
{
    dictionary ode;
    ode.add("solver", method);
    if (count) ode.add("substeps", count);
    model.set("ODESolver", ode);
}

dictionary settings(bool batch, bool fixed = true)
{
    IStringStream stream
    (
        "tissue endocardialCells; sex neutral; ODESolver { solver RKF45; "
        "absTol 1e-10; relTol 1e-8; } "
        "singleCellStimulus { stim_start 0; stim_duration 1; stim_amplitude 60; "
        "stim_period_S1 1000; nstim1 1; stim_period_S2 0; nstim2 0; } "
        "initialStates { Ca_TRPN 0.0319778784167468; TmBlocked 0.992378492940848; "
        "XW 0.00285370717430549; XS 0.00191507884532543; }"
    );
    dictionary dict(stream);
    if (batch && fixed) fixedSettings(dict, "euler");
    dict.add("ionicModel", word(batch ? "TWorldcompactBatched" : "TWorld"));
    dict.add("activeTensionModel", word(batch ? "LandNiedererTWorldBatched" : "LandNiedererTWorld"));
    return dict;
}

void integrationSettings()
{
    auto ion = ionicModel::New(settings(true, false), 1, 1e-5, true);
    const dictionary tension = settings(true, false);
    auto land = activeTensionModel::New(tension, 1);
    const std::vector<const cellOdeModel*> models{ion->cellOde(), land->cellOde()};
    auto reject = [&](const char* text, const char* message)
    {
        IStringStream stream(text);
        dictionary d(stream);
        const bool previous = FatalIOError.throwExceptions();
        bool failed = false;
        try
        {
            cellIntegrationPlan plan;
            plan.configure(models, {&d, &tension}, 0, true);
        }
        catch (const Foam::error& e)
        {
            failed = e.message().find(message) != string::npos;
        }
        FatalIOError.throwExceptions(previous);
        if (!failed)
            FatalErrorInFunction << "Expected rejection of " << text << exit(FatalError);
    };
    reject("solver RKF45;", "top-level solver");
    reject("ODESolver { solver RKF45; } batchedSubsteps 2;", "top-level batchedSubsteps");
    reject("ODESolver { solver euler; substeps 0; }", "positive");
    reject("ODESolver { solver euler; absTol 1e-6; }", "adaptive controls");
    reject("ODESolver { solver RKF45; substeps 3; }", "substeps requires");
    reject("ODESolver { solver euler; }", "mix fixed and adaptive");

    dictionary limited(tension), other(tension);
    limited.subDict("ODESolver").set("maxSteps", label(123));
    for (bool reverse : {true, false})
    {
        cellIntegrationPlan plan;
        const dictionary& solver = plan.configure
        (
            models, {reverse ? &limited : &other, reverse ? &other : &limited}, 0, true
        );
        check(solver.get<label>("maxSteps"), 123, 0, "shared controller limit");
    }
    other.subDict("ODESolver").set("maxSteps", label(456));
    const bool previous = FatalIOError.throwExceptions();
    bool failed = false;
    try
    {
        cellIntegrationPlan plan;
        plan.configure(models, {&limited, &other}, 0, true);
    }
    catch (const Foam::error& e)
    {
        failed = e.message().find("matching maxSteps") != string::npos;
    }
    FatalIOError.throwExceptions(previous);
    if (!failed) FatalErrorInFunction << "Conflicting maxSteps accepted" << exit(FatalError);

    dictionary scaled(tension);
    scaled.subDict("ODESolver").set("safeScale", 0.8);
    FatalIOError.throwExceptions();
    failed = false;
    try
    {
        cellIntegrationPlan plan;
        plan.configure(models, {&tension, &scaled}, 0, true);
    }
    catch (const Foam::error& e)
    {
        failed = e.message().find("same safeScale") != string::npos;
    }
    FatalIOError.throwExceptions(previous);
    if (!failed) FatalErrorInFunction << "Conflicting safeScale accepted" << exit(FatalError);
}

void standaloneAdaptive()
{
    dictionary a = settings(false), b = settings(true, false);
    a.remove("initialStates");
    b.remove("initialStates");
    a.set("ionicModel", word("TNNP"));
    b.set("ionicModel", word("TNNPcompactBatched"));
    a.set("activeTensionModel", word("LandNiederer"));
    b.set("activeTensionModel", word("LandNiedererBatched"));
    const scalar dt = 1e-5;
    for (bool internal : {false, true})
    {
        auto ia = ionicModel::New(a, 2, dt, internal);
        auto ib = ionicModel::New(b, 2, dt, internal);
        auto ma = activeTensionModel::New(a, 2);
        auto mb = activeTensionModel::New(b, 2);
        driver ca;
        ma->setElectromechanicalSignalProvider(ca);
        mb->setElectromechanicalSignalProvider(ca);
        scalarField vm(2, -0.08), ramp(2, 2), stretch(2, 1);
        vm[1] = -0.063;
        ramp[1] = -3;
        scalarField ja(2), jb(2), ta(2), tb(2);
        for (label k=0; k<50; ++k)
        {
            if (!internal && k%2)
            {
                ia->setVmRate(ramp);
                ib->setVmRate(ramp);
            }
            ia->advanceReaction(k*dt, dt, vm, ja);
            ib->advanceReaction(k*dt, dt, vm, jb);
            stretch[1] -= 0.00001;
            ma->calculateTension(k*dt, dt, stretch, ta);
            mb->calculateTension(k*dt, dt, stretch, tb);
            forAll(vm, i)
            {
                check(ja[i], jb[i], 1e-8, "standalone adaptive current");
                check(ta[i], tb[i], 1e-8, "standalone adaptive tension");
                const auto& y = (*ia->ioStatesPtr())[i];
                const auto& z = (*ma->states())[i];
                forAll(y, j) check(y[j], (*ib->ioStatesPtr())[i][j], 1e-8, "adaptive ion");
                forAll(z, j) check(z[j], (*mb->states())[i][j], 1e-8, "adaptive Land");
            }
        }
    }
}

// A large change resets the streak. Subsequent changes around zero
// must pass only with the absolute allowance. Hold ionic states fixed.
void pacingTolerance()
{
    prePacingIO::PrePacingConfig cfg;
    check(cfg.relativeTolerance(false), 1e-4, 0, "ionic pacing default");
    check(cfg.relativeTolerance(true), 1e-3, 0, "coupled pacing default");
    dictionary options;
    options.set("tolerance", 5e-4);
    prePacingIO::readEntries(options, cfg);
    prePacingIO::readEntries(dictionary::null, cfg);
    check(cfg.relativeTolerance(true), 5e-4, 0, "inherited pacing tolerance");
    check(cfg.relativeTolerance(false), 5e-4, 0, "explicit ionic tolerance");

    struct probe : prePacingCoupling
    {
        label beat = 0;
        void advance(scalar, scalar, scalarField&, scalarField&) override { ++beat; }
        scalarField state() const override
        {
            const scalar values[] = {0, 0, 1, 0, 4e-11, -4e-11};
            return scalarField(1, values[beat]);
        }
    } coupled;
    auto ionic = ionicModel::New(settings(false), 1, 1e-5, true);
    check
    (
        ionic->prePaceToConvergence(1, 1e-4, 1e-10, 1, 5, 1000, &coupled),
        5, 0, "pre-pacing near zero and consecutive beats"
    );
}

// Read through the IO view before the first reaction, as the PDE does.
void regionalInitialStates(bool batch)
{
    IStringStream stream
    (
        "mode namedRegions; transitionMode blend; transitionWidth 0.1; "
        "smoothing smoothstep; field t; regions { "
        "endocardialCells { range (0 0.3); } mCells { range (0.3 0.7); } "
        "epicardialCells { range (0.7 1); } }"
    );
    dictionary regions(stream);
    dictionary d = settings(batch);
    d.remove("initialStates");
    d.remove("singleCellStimulus");
    auto cells = ionicModel::New(d, 3, 1e-5, false);
    const wordList names({"epicardialCells", "endocardialCells", "mCells"});
    const scalarField positions({0.9, 0.1, 0.5});
    cells->configureIonicHeterogeneity(positions, regions);
    const auto& rows = *cells->ioStatesPtr();
    forAll(names, i)
    {
        d.set("tissue", names[i]);
        auto isolated = ionicModel::New(d, 1, 1e-5, false);
        const auto& expected = (*isolated->ioStatesPtr())[0];
        check(rows[i].size(), expected.size(), 0, "regional state width");
        forAll(expected, j)
            check(rows[i][j], expected[j], 0, "regional initial state");
    }
}

// A minimal third component lets the test exercise scheduling independently
// of either physical library. With a rate as its own input it is cyclic.
struct cyclicModel : cellOdeModel
{
    label cellSize(unsigned) const override { return 1; }
    unsigned rateSignals() const override { return couplingSignalBit(CouplingSignal::ACTIVE_TENSION); }
    unsigned requiredSignals(unsigned) const override { return rateSignals(); }
    void initialiseCell(label, scalar*, unsigned) const override {}
    void cellRates
    (
        label, scalar, const scalar*, scalar*, const cellOdeInputs&,
        cellSignals&, unsigned, cellGate*
    ) const override {}
};

void invalidAssemblies()
{
    const dictionary d = settings(false);
    auto ion = ionicModel::New(d, 1, 1e-5, true);
    auto land = activeTensionModel::New(d, 1);
    const auto* im = ion->cellOde();
    const auto* tm = land->cellOde();
    cyclicModel cycle;
    const auto reject = [&](std::vector<const cellOdeModel*> models, const char* text)
    {
        const bool previous = FatalError.throwExceptions();
        bool rejected = false;
        try
        {
            cellIntegrationGroup invalid(models, d.subDict("ODESolver"));
        }
        catch (const Foam::error& e)
        {
            rejected = e.message().find(text) != string::npos;
        }
        FatalError.throwExceptions(previous);
        if (!rejected)
        {
            FatalErrorInFunction << "Expected " << text << exit(FatalError);
        }
    };
    reject({tm}, "No cell model or caller provides");
    reject({im, im}, "already provides");
    reject({im, &cycle}, "in a cycle");
}

// Native fixed-step models retain separate substep counts. Compare each
// with repeated single steps at the same constant stretch and calcium.
void independentSubsteps(const word& method)
{
    dictionary base = settings(true);
    dictionary tension(base), tensionRef(base);
    fixedSettings(base, method);
    dictionary ionic(base);
    ionic.subDict("ODESolver").set("substeps", label(4));
    tension.subDict("ODESolver").set("substeps", label(2));
    const scalar dt = 8e-6;
    auto ion = ionicModel::New(ionic, 1, dt, true);
    auto ionRef = ionicModel::New(base, 1, dt/4, true);
    auto land = activeTensionModel::New(tension, 1);
    auto landRef = activeTensionModel::New(tensionRef, 1);
    driver ca;
    land->setElectromechanicalSignalProvider(ca);
    landRef->setElectromechanicalSignalProvider(ca);
    scalarField vm(1, Zero), im(1, Zero), lambda(1, 1), ta(1, Zero);
    for (label k=0; k<32; ++k)
    {
        const scalar t = k*dt;
        ion->advanceReaction(t, dt, vm, im);
        land->calculateTension(t+dt, dt, lambda, ta);
        for (label j=0; j<4; ++j)
        {
            ionRef->advanceReaction(t+j*dt/4, dt/4, vm, im);
        }
        for (label j=1; j<=2; ++j)
        {
            landRef->calculateTension(t+j*dt/2, dt/2, lambda, ta);
        }
        const scalarField y(ion->stateVariableValues());
        const scalarField ref(ionRef->stateVariableValues());
        forAll(y, i) check(y[i], ref[i], 1e-13, "batched ionic substeps");
        const auto& z = (*land->states())[0];
        const auto& target = (*landRef->states())[0];
        forAll(z, i) check(z[i], target[i], 1e-13, "batched tension substeps");
    }
}

// The selection determines the blocks. Feedback changes only the exchange
// and the native occupancy retained in the ionic block.
void selectedModels(bool batched)
{
    dictionary base = settings(batched, false);
    driver ca;

    IStringStream stream
    (
        "batchSize 3;"
    );
    dictionary d(stream);
    for (label selection=1; selection<=4; ++selection)
    {
        auto ion = ionicModel::New(base, 4, 1e-6, true);
        auto land = activeTensionModel::New(base, 4);
        const bool withIon = selection != 2;
        const bool withLand = selection != 1;
        const bool feedback = selection == 4;
        if (feedback) d.set("troponinFeedback", Switch(true));
        PtrList<cellIntegrationGroup> groups;
        mountCells
        (
            withIon ? &ion() : nullptr, withLand ? &land() : nullptr, 4, d, groups,
            withIon ? nullptr : &ca
        );
        check(groups.size(), 2, 0, "full batch and tail");
        cellOdeLayout layout = stretched();
        if (!withIon) layout.prescribed |= couplingSignalBit(CouplingSignal::CAI);
        if (feedback) layout.exchanges = couplingSignalBit(CouplingSignal::TROPONIN_BINDING_RATE);
        std::vector<const cellOdeModel*> blocks;
        if (withIon) blocks.push_back(ion->cellOde());
        if (withLand) blocks.push_back(land->cellOde());
        cellIntegrationGroup reference(blocks, base.subDict("ODESolver"), layout);
        // Change just the tail through its native owner, then restore it
        // through the assembly. The neighbouring points must stay intact.
        const auto storage = withIon ? ion->cellStorage(layout.exchanges)
                                     : land->cellStorage(layout.exchanges);
        const scalarField saved(groups[1].states());
        const label last = storage.size()-1;
        storage.value(3, last) += 0.125;
        check(groups[1].states()[last], saved[last]+0.125, 0, "native write");
        check(groups[0].states()[last], saved[last], 0, "neighbour state");
        groups[1].restorePoint(0, saved);
        check(storage.value(3, last), saved[last], 0, "native restore");
        const label expected = (withIon ? (feedback ? 87 : 88) : 0)
                             + (withLand ? 6 : 0);
        for (auto& cells : groups)
        {
            check(cells.nEqns(), expected, 0, "selected equation count");
            for (label j=0; j<cells.lanes(); ++j)
            {
                cells.inputs(j).stimulated = true;
            }
        }
        reference.inputs(0) = groups[0].inputs(0);
        if (!withIon) reference.inputs(0).prescribed[CouplingSignal::CAI] = 0.0007;
        for (label k=0; k<16; ++k)
        {
            const scalar t = k/16.0;
            reference.advance(t, t+1.0/16);
            for (auto& cells : groups)
            {
                cells.advance(t, t+1.0/16);
                for (label j=0; j<cells.lanes(); ++j)
                {
                    forAll(reference.states(), i)
                    {
                        check(cells.states(j)[i], reference.states()[i], 0, "selected state");
                    }
                }
            }
        }
    }
}

struct voltageDriver : ElectromechanicalSignalProvider
{
    scalar voltage = 20;
    bool hasSignal(CouplingSignal s) const override { return s == CouplingSignal::VM; }
    scalar signal(label i, CouplingSignal) const override { return i ? voltage : -80; }
};

// Only the second block evolves. Its tolerances must control rejection
// even though the first block supplies the shared RKF45 controller.
void adaptiveSlices()
{
    struct exponential : cellOdeModel
    {
        scalar coefficient = 0;
        label cellSize(unsigned) const override { return 1; }
        unsigned requiredSignals(unsigned) const override { return 0; }
        void initialiseCell(label, scalar* y, unsigned) const override { y[0] = 1; }
        void cellRates
        (
            label, scalar, const scalar* y, scalar* r, const cellOdeInputs&,
            cellSignals&, unsigned, cellGate*
        ) const override { r[0] = coefficient*y[0]; }
    } constant, growing;
    growing.coefficient = 1;
    IStringStream a("ODESolver { solver RKF45; absTol 0.1; relTol 0.1; }");
    IStringStream b("ODESolver { solver RKF45; absTol 1e-12; relTol 1e-12; }");
    dictionary loose(a), tight(b);
    const std::vector<const cellOdeModel*> models{&constant, &growing};
    for (bool strict : {false, true})
    {
        cellIntegrationPlan plan;
        const dictionary& solver = plan.configure
        (
            models, {&loose, strict ? &tight : &loose}, 0, false
        );
        cellIntegrationGroup g(models, solver, stretched(), nullptr, plan);
        scalar step = 1;
        g.advancePoint(0, 0, 1, step);
        check(g.states()[0], 1, 0, "constant block");
        if (strict) check(g.states()[1], std::exp(1.0), 1e-10, "second block tolerance");
        else if (mag(g.states()[1]-std::exp(1.0)) < 1e-7)
        {
            FatalErrorInFunction << "Loose reference was too accurate" << exit(FatalError);
        }
    }
}

void providerChecks()
{
    dictionary d = settings(false);
    d.remove("initialStates");
    auto land = activeTensionModel::New(d, 1);
    auto ion = ionicModel::New(d, 1, 1e-6, true);
    dictionary n(d);
    n.set("activeTensionModel", word("NashPanfilov"));
    auto nash = activeTensionModel::New(n, 2);
    driver ca;
    voltageDriver vm;
    dictionary coupling;
    const auto reject = [&]
    (
        ionicModel* i, activeTensionModel* t,
        const ElectromechanicalSignalProvider* external, const char* message
    )
    {
        const bool previous = FatalIOError.throwExceptions();
        bool rejected = false;
        try
        {
            PtrList<cellIntegrationGroup> invalid;
            mountCells(i, t, 1, coupling, invalid, external);
        }
        catch (const Foam::error& e)
        {
            rejected = e.message().find(message) != string::npos;
        }
        FatalIOError.throwExceptions(previous);
        if (!rejected)
        {
            FatalErrorInFunction << "Expected " << message << exit(FatalError);
        }
    };
    // A verification law has no reaction block. Selecting it as a
    // physical pair must fail even without troponin feedback.
    dictionary verification(d);
    verification.set("activeTensionModel", word("ManufacturedElectromechanics"));
    auto law = activeTensionModel::New(verification, 1);
    const bool throwing = FatalIOError.throwExceptions();
    bool rejected = false;
    try
    {
        cellModelAssembly::reactionBlocks invalid;
        cellModelAssembly::mountReaction(ion(), law(), coupling, invalid);
    }
    catch (const Foam::error& e)
    {
        rejected = e.message().find("cannot be mounted in a shared cell system") != string::npos;
    }
    FatalIOError.throwExceptions(throwing);
    if (!rejected)
        FatalErrorInFunction << "Sequential fallback accepted" << exit(FatalError);

    reject(nullptr, &land(), nullptr, "Cai");
    reject(nullptr, &land(), &vm, "Cai");
    reject(nullptr, &nash(), &ca, "Vm");
    PtrList<cellIntegrationGroup> cells;
    mountCells(nullptr, &nash(), 2, coupling, cells, &vm);
    auto& g = cells[0];
    g.advance(0, 0.1);
    check(g.output(0, 0.1)[CouplingSignal::ACTIVE_TENSION], 0, 0, "resting Vm");
    g.selectGroup(1);
    g.advance(0, 0.1);
    const scalar peak = g.output(0, 0.1)[CouplingSignal::ACTIVE_TENSION];
    check(peak, 47.9*(1-std::exp(-1.0/12.9)), 1e-8, "Vm provider and clock");
    vm.voltage = -80;
    scalarField rates(g.nEqns());
    g.derivatives(0.1, g.states(), rates);
    check(rates[0], -peak/12.9, 1e-10, "trial provider refresh");
    g.advance(0.1, 0.2);
    check(g.output(0, 0.2)[CouplingSignal::ACTIVE_TENSION], peak*std::exp(-0.1/12.9), 1e-8, "provider refresh");

    coupling.set("troponinFeedback", Switch(true));
    reject(nullptr, &land(), &ca, "troponinBindingRate");
    reject(&ion(), &nash(), nullptr, "troponinBindingRate");
    dictionary tnnpSettings(d);
    tnnpSettings.set("ionicModel", word("TNNP"));
    auto tnnp = ionicModel::New(tnnpSettings, 1, 1e-6, true);
    reject(&tnnp(), &land(), nullptr, "troponinBindingRate");
    coupling.set("troponinFeedback", Switch(false));
    dictionary other(d);
    other.subDict("ODESolver").set("solver", word("RKDP45"));
    auto incompatible = activeTensionModel::New(other, 1);
    reject(&ion(), &incompatible(), nullptr, "matching ODE methods");
    dictionary bi = settings(true), bt = settings(true);
    bi.subDict("ODESolver").set("substeps", label(2));
    bt.subDict("ODESolver").set("substeps", label(3));
    auto batchedIon = ionicModel::New(bi, 1, 1e-6, true);
    auto batchedLand = activeTensionModel::New(bt, 1);
    reject(&batchedIon(), &batchedLand(), nullptr, "matching substeps");
}

// Compare compact ionic states with native batched updates and all joint
// states with individually scheduled common stages, with feedback on and off.
void fixedStages(const word& method, bool feedback)
{
    dictionary di = settings(true), dt = settings(true), coupling;
    fixedSettings(di, method);
    di.subDict("ODESolver").set("substeps", label(4));
    dt.subDict("ODESolver").set("substeps", label(4));
    coupling.set("troponinFeedback", Switch(feedback));
    auto ion = ionicModel::New(di, 1, 1e-6, true);
    auto independent = ionicModel::New(di, 1, 1e-6, true);
    auto tension = activeTensionModel::New(dt, 1);
    PtrList<cellIntegrationGroup> groups, reference;
    mountCells(&ion(), &tension(), 1, coupling, groups);
    di.subDict("ODESolver").set("substeps", label(1));
    dictionary rt(dt);
    rt.subDict("ODESolver").set("substeps", label(1));
    auto single = ionicModel::New(di, 1, 1e-6, true);
    auto land = activeTensionModel::New(rt, 1);
    mountCells(&single(), &land(), 1, coupling, reference);
    auto& g = groups[0];
    auto& r = reference[0];
    scalarField vm(1, Zero), current(1, Zero);
    const scalar h = 1.0/128;
    for (label k=0; k<256; ++k)
    {
        const scalar t = k*h;
        g.inputs(0).stimulated = t < 1;
        r.inputs(0) = g.inputs(0);
        g.advance(t, t+h);
        for (label j=0; j<4; ++j) r.advance(t+j*h/4, t+(j+1)*h/4);
        forAll(g.states(), i) check(g.states()[i], r.states()[i], 0, "fixed stages");
        if (!feedback && t+h < 1)
        {
            independent->advanceReaction(t*0.001, h*0.001, vm, current);
            scalarField native(88);
            independent->cellOde()->initialiseCell(0, native.data(), 0);
            forAll(native, i) check(g.states()[i], native[i], 1e-10, "native fixed ionic");
        }
    }
}

// Compare native state-major updates with the independent point evaluator.
// Two full groups and a tail use different pulse and stretch inputs.
void nativeRanges(const word& method, bool feedback)
{
    dictionary di = settings(true), dt = settings(true), coupling;
    fixedSettings(di, method);
    di.subDict("ODESolver").set("substeps", label(4));
    coupling.set("troponinFeedback", Switch(feedback));
    coupling.set("batchSize", label(4));
    auto ion = ionicModel::New(di, 10, 1e-6, true);
    auto land = activeTensionModel::New(dt, 10);
    PtrList<cellIntegrationGroup> groups;
    mountCells(&ion(), &land(), 10, coupling, groups);
    const std::vector<const cellOdeModel*> models{ion->cellOde(), land->cellOde()};
    cellOdeLayout layout = stretched();
    layout.lanes = 10;
    if (feedback) layout.exchanges = couplingSignalBit(CouplingSignal::TROPONIN_BINDING_RATE);
    cellIntegrationPlan plan;
    const auto& solver = plan.configure(models, {&di, &dt}, layout.exchanges, true);
    cellIntegrationGroup reference(models, solver, layout, nullptr, plan);
    const scalar h = 1.0/128;
    for (label k=0; k<64; ++k)
    {
        for (auto& cells : groups)
        {
            for (label g=0; g<cells.groups(); ++g)
            {
                cells.selectGroup(g);
                for (label j=0; j<cells.lanes(); ++j)
                {
                    const label i = cells.firstPoint()+j;
                    auto& input = cells.inputs(j);
                    input.stimulated = i%3 != 1 && k > i;
                    input.prescribed[CouplingSignal::STRETCH] = 1-i*0.002;
                    input.prescribed[CouplingSignal::STRETCH_RATE] = -i*0.0001;
                    reference.inputs(i) = input;
                }
                cells.advance(k*h, (k+1)*h);
            }
        }
        reference.advance(k*h, (k+1)*h);
        for (const auto& cells : groups)
        {
            for (label j=0; j<cells.lanes()*cells.groups(); ++j)
            {
                const label i = cells.startPoint()+j;
                const auto& y = cells.acceptedPoint(j);
                scalarField native(y.size());
                label offset = 0;
                for (const auto* model : models)
                {
                    model->initialiseCell(i, native.data()+offset, layout.exchanges);
                    offset += model->cellSize(layout.exchanges);
                }
                forAll(y, n)
                {
                    check(y[n], native[n], 0, "native accepted storage");
                    check(y[n], reference.states(i)[n], 1e-10, "native range");
                }
            }
        }
    }
}

// Verify the domain boundary with different voltages, opposite ramp rates
// and a partial tail. Current refresh must observe the accepted state only.
void reactionBoundary(bool batched, bool fixed, bool feedback)
{
    dictionary d = settings(batched, fixed), coupling;
    d.remove("singleCellStimulus");
    if (fixed) d.subDict("ODESolver").set("substeps", label(4));
    d.set("troponinFeedback", Switch(feedback));
    coupling.set("batchSize", label(2));
    const scalar dt = 1e-5;
    auto ion = ionicModel::New(d, 3, dt, false);
    auto land = activeTensionModel::New(d, 3);
    cellModelAssembly::reactionBlocks groups;
    cellModelAssembly::mountReaction(ion(), land(), coupling, groups);

    scalarField vm(3, -0.080), ramp(3, 0), current(3), observed(3), actual(3);
    scalarField stretch(3, 1), ta(3, 0);
    vm[1] = -0.075;
    vm[2] = -0.070;
    ramp[0] = 2;
    ramp[1] = -3;
    ramp[2] = 1;
    for (label k=0; k<12; ++k)
    {
        if (k%2) ion->setVmRate(ramp);
        stretch[2] -= 0.0001;
        cellModelAssembly::advanceReaction
        (
            groups, ion(), land(), k*dt, dt, vm, current, stretch, ta
        );
        ion->clearVmRate();
        if (!ion->VmFromState(actual))
            FatalErrorInFunction << "No voltage state" << exit(FatalError);
        forAll(actual, i)
        {
            check(actual[i], vm[i]+(k%2 ? dt*ramp[i] : 0), 1e-13, "shared ramp");
            check(land->previousStretch(i), stretch[i], 0, "accepted stretch");
            check(ta[i], acceptedTension(land(), i), 1e-12, "accepted tension");
        }
        const scalarField before(groups[0].groups[1].states());
        ion->evaluateIonicCurrent((k+1)*dt, actual, observed);
        forAll(current, i) check(current[i], observed[i], 1e-10, "shared current");
        ion->evaluateIonicCurrent((k+1)*dt, vm, observed);
        const auto& after = groups[0].groups[1].states();
        forAll(before, i) check(after[i], before[i], 0, "shared refresh changed state");
    }
}

void executionCompatibility()
{
    for (bool batch : {false, true})
    {
        const dictionary d = settings(batch);
        const dictionary other = settings(!batch);
        auto ion = ionicModel::New(d, 1, 1e-6, true);
        auto land = activeTensionModel::New(other, 1);
        land->setElectromechanicalSignalProvider(ion());
        const bool previous = FatalError.throwExceptions();
        bool rejected = false;
        try
        {
            land->validateProvider();
        }
        catch (const Foam::error& e)
        {
            rejected = e.message().find("matching scalar or batched") != string::npos;
        }
        FatalError.throwExceptions(previous);
        if (!rejected)
        {
            FatalErrorInFunction << "Mixed execution accepted" << exit(FatalError);
        }
    }
}

// Compare all accepted states, signals and current across both layouts.
// A partial final group checks the physical point index and the SBDF2 ramp.
List<scalarField> assembledTrace
(
    dictionary d, const word& tensionName, bool batched, bool internal,
    const word& method = word::null
)
{
    dictionary options, mech;
    options.set("batchSize", label(2));
    mech.set("activeTensionModel", batched ? word(tensionName + "Batched") : tensionName);
    mech.set("ODESolver", d.subDict("ODESolver"));
    if (!internal) d.remove("singleCellStimulus");
    if (!method.empty())
    {
        fixedSettings(d, method);
        fixedSettings(mech, "euler");
    }
    const scalar dt = 1e-6;
    auto ion = ionicModel::New(d, 3, dt, internal);
    auto tension = activeTensionModel::New(mech, 3);
    tension->setElectromechanicalSignalProvider(ion());
    tension->validateProvider();
    cellModelAssembly::reactionBlocks groups;
    cellModelAssembly::mountReaction(ion(), tension(), options, groups);

    scalarField vm({-0.08,-0.062,-0.055}), ramp({2,-3,1});
    scalarField stretch(3, 1), ta(3, Zero), current(3), observed(3), actual(3);
    List<scalarField> trace(12);
    forAll(trace, k)
    {
        if (!internal) ion->setVmRate(ramp);
        stretch[2] -= 0.00001;
        cellModelAssembly::advanceReaction
        (
            groups, ion(), tension(), k*dt, dt, vm, current, stretch, ta
        );
        ion->clearVmRate();
        if (!ion->VmFromState(actual))
            FatalErrorInFunction << "Missing Vm" << exit(FatalError);
        ion->evaluateIonicCurrent((k+1)*dt, actual, observed);
        const auto& y = *ion->ioStatesPtr();
        const auto& z = *tension->states();
        auto& row = trace[k];
        row.setSize(3*(y[0].size()+z[0].size()+2));
        label n = 0;
        forAll(actual, i)
        {
            if (!internal) check(actual[i], vm[i]+dt*ramp[i], 1e-12, "assembled ramp");
            check(observed[i], current[i], 1e-8, "accepted ionic current");
            row[n++] = ta[i];
            row[n++] = current[i];
            for (scalar v : y[i]) row[n++] = v;
            for (scalar v : z[i]) row[n++] = v;
        }
    }
    return trace;
}

void assembledFamilies()
{
    for (const word& name : wordList
        ({
            "AlievPanfilov", "BuenoOrovio", "Courtemanche", "Fabbri",
            "Gaur", "Grandi", "PerisYague", "Stewart", "TNNP",
            "ToRORd_dynCl", "Trovato", "TWorld"
        }))
    {
        dictionary d = settings(false);
        d.remove("initialStates");
        d.set("ionicModel", name);
        if
        (
            name != "BuenoOrovio" && name != "TNNP"
         && name != "ToRORd_dynCl" && name != "TWorld"
        )
        {
            d.set("tissue", word("myocyte"));
        }
        dictionary batch(d);
        batch.set("ionicModel", word(name + "compactBatched"));
        auto ion = ionicModel::New(d, 1, 1e-6, true);
        for (const word& tension : wordList({"NashPanfilov", "LandNiederer"}))
        {
            if (tension == "LandNiederer" && !ion->hasSignal(CouplingSignal::CAI)) continue;
            for (bool internal : {false,true})
            {
                Info<< "Checking " << name << " + " << tension << " internal=" << internal << endl;
                const auto ref = assembledTrace(d, tension, false, internal);
                const auto test = assembledTrace(batch, tension, true, internal);
                forAll(ref, k)
                    forAll(ref[k], j)
                        check(test[k][j], ref[k][j], 1e-8, "assembled scalar/batch");
                if (name == "TNNP")
                {
                    for (const word& method : wordList({"euler","rushLarsen"}))
                    {
                        const auto fixed = assembledTrace(batch, tension, true, internal, method);
                        forAll(ref, k)
                            forAll(ref[k], j)
                                check(fixed[k][j], ref[k][j], 1e-3, "assembled fixed step");
                    }
                }
            }
        }
    }
}

// A composite may use independent methods on non-contiguous points.
// The third block represents a region absent from this rank.
void compositeReaction()
{
    dictionary a = settings(false);
    a.remove("initialStates");
    a.remove("singleCellStimulus");
    a.set("ionicModel", word("TNNP"));
    dictionary b(a);
    b.set("ionicModel", word("TWorldcompactBatched"));
    fixedSettings(b, "rushLarsen");
    b.subDict("ODESolver").set("substeps", label(3));
    UPtrList<const dictionary> members(3);
    members.set(0, &a);
    members.set(1, &b);
    members.set(2, &a);
    const labelList block({1, 0, 1, 0, 1});
    const scalar dt = 1e-6;
    compositeIonicModel population
    (
        a, wordList({"first", "second", "absent"}), members, block, dt
    );
    PtrList<ionicModel> independent(block.size());
    forAll(block, i)
        independent.set(i, ionicModel::New(members[block[i]], 1, dt).ptr());

    scalarField vm({-0.08, -0.07, -0.075, -0.066, -0.062});
    scalarField ramp({1, -3, 2, 4, -2}), current(block.size()), observed(block.size());
    for (label k=0; k<4; ++k)
    {
        if (k%2) population.setVmRate(ramp);
        population.advanceReaction(k*dt, dt, vm, current);
        if (population.hasVmRate())
            FatalErrorInFunction << "Composite retained Vm rate" << exit(FatalError);
        population.evaluateIonicCurrent((k+1)*dt, vm, observed);
        label local[2] = {};
        forAll(block, i)
        {
            auto& ref = independent[i];
            scalarField v(1, vm[i]), rate(1, ramp[i]), im(1);
            if (k%2) ref.setVmRate(rate);
            ref.advanceReaction(k*dt, dt, v, im);
            check(current[i], im[0], 1e-12, "composite current");
            ref.evaluateIonicCurrent((k+1)*dt, v, im);
            check(observed[i], im[0], 1e-12, "composite current refresh");
            const auto& member = population.member(block[i]);
            const auto& actual = (*member.ioStatesPtr())[local[block[i]]++];
            const auto& expected = (*ref.ioStatesPtr())[0];
            forAll(expected, j)
                check(actual[j], expected[j], 1e-12, "composite accepted state");
        }
    }
}

// A single tension population remains in mesh order even when each
// electrical member has its own state width, local index and substeps.
void compositeCoupling(bool batched, bool fixed, bool feedback)
{
    dictionary a = settings(batched, fixed), options;
    a.remove("singleCellStimulus");
    dictionary b(a);
    if (!feedback)
    {
        b.set("ionicModel", word(batched ? "TNNPcompactBatched" : "TNNP"));
        b.remove("initialStates");
    }
    else b.set("tissue", word("epicardialCells"));
    if (fixed)
    {
        fixedSettings(a, "rushLarsen");
        a.subDict("ODESolver").set("substeps", label(3));
        fixedSettings(b, "euler");
        b.subDict("ODESolver").set("substeps", label(2));
    }
    dictionary mech = settings(batched, fixed);
    if (!feedback)
    {
        mech.remove("initialStates");
        mech.set("activeTensionModel", word(batched ? "LandNiedererBatched" : "LandNiederer"));
    }
    options.set("batchSize", label(2));
    mech.set("troponinFeedback", Switch(feedback));
    UPtrList<const dictionary> members(3);
    members.set(0, &a);
    members.set(1, &b);
    members.set(2, &a);
    const labelList block({1, 0, 1, 0, 1});
    const scalar dt = 1e-5;
    compositeIonicModel population
    (
        a, wordList({"first", "second", "absent"}), members, block, dt
    );
    auto tension = activeTensionModel::New(mech, block.size());
    tension->setElectromechanicalSignalProvider(population);
    tension->validateProvider();
    cellModelAssembly::reactionBlocks assembled;
    cellModelAssembly::mountReaction(population, tension(), options, assembled);
    check(assembled[2].groups.size(), 0, 0, "empty local member");

    PtrList<ionicModel> ions(block.size());
    PtrList<activeTensionModel> muscles(block.size());
    PtrList<cellModelAssembly::reactionBlocks> references(block.size());
    forAll(block, i)
    {
        ions.set(i, ionicModel::New(members[block[i]], 1, dt).ptr());
        muscles.set(i, activeTensionModel::New(mech, 1).ptr());
        muscles[i].setElectromechanicalSignalProvider(ions[i]);
        references.set(i, new cellModelAssembly::reactionBlocks);
        cellModelAssembly::mountReaction(ions[i], muscles[i], options, references[i]);
    }

    scalarField vm({-0.08, -0.07, -0.075, -0.066, -0.062});
    scalarField ramp({1, -3, 2, 4, -2}), current(block.size());
    scalarField stretch(block.size(), 1), ta(block.size());
    for (label k=0; k<10; ++k)
    {
        forAll(stretch, i) stretch[i] += (i-2)*0.00002;
        if (k%2) population.setVmRate(ramp);
        cellModelAssembly::advanceReaction
        (
            assembled, population, tension(), k*dt, dt, vm, current, stretch, ta
        );
        population.clearVmRate();
        label local[2] = {};
        forAll(block, i)
        {
            scalarField v(1, vm[i]), rate(1, ramp[i]), im(1), lambda(1, stretch[i]), force(1);
            if (k%2) ions[i].setVmRate(rate);
            cellModelAssembly::advanceReaction
            (
                references[i], ions[i], muscles[i], k*dt, dt, v, im, lambda, force
            );
            ions[i].clearVmRate();
            check(current[i], im[0], 1e-12, "mapped ionic current");
            check(ta[i], force[0], 1e-12, "mapped tension");
            check(tension->previousStretch(i), stretch[i], 0, "mapped stretch");
            const auto& member = population.member(block[i]);
            const auto& y = (*member.ioStatesPtr())[local[block[i]]++];
            const auto& z = (*tension->states())[i];
            forAll(y, j)
                check(y[j], (*ions[i].ioStatesPtr())[0][j], 1e-12, "mapped ionic state");
            forAll(z, j)
                check(z[j], (*muscles[i].states())[0][j], 1e-12, "mapped tension state");
        }
    }
}

// Exercise the full native layouts, including prescribed Vm and a one-step
// SBDF2 ramp. The optional binary stream is for same-platform comparisons.
void voltagePolicies(bool batched, std::ostream* trace = nullptr)
{
    for (const word& name : wordList
        ({
            "AlievPanfilov", "BuenoOrovio", "Courtemanche", "Fabbri",
            "Gaur", "Grandi", "PerisYague", "Stewart", "TNNP",
            "ToRORd_dynCl", "Trovato", "TWorld"
        }))
    {
        dictionary d = settings(batched);
        d.remove("initialStates");
        d.set("ionicModel", batched ? word(name + "compactBatched") : name);
        if
        (
            name != "BuenoOrovio" && name != "TNNP"
         && name != "ToRORd_dynCl" && name != "TWorld"
        )
        {
            d.set("tissue", word("myocyte"));
        }
        for (bool internal : {false, true})
        {
            const scalar dt = 1e-6;
            auto model = ionicModel::New(d, 2, dt, internal);
            scalarField vm(2, -0.08), im(2, Zero), rate(2, 1.5), observed(2, Zero);
            vm[1] = -0.075;
            rate[1] = -2;
            for (label k=0; k<20; ++k)
            {
                if (!internal && k%2) model->setVmRate(rate);
                model->advanceReaction(k*dt, dt, vm, im);
                if (model->hasVmRate())
                {
                    FatalErrorInFunction << name << " retained Vm rate" << exit(FatalError);
                }
                if (!internal)
                {
                    scalarField actual(2, Zero);
                    if (!model->VmFromState(actual))
                    {
                        FatalErrorInFunction << name << " missing Vm" << exit(FatalError);
                    }
                    forAll(actual, i)
                    {
                        const scalar delta = k%2 ? rate[i]*dt : 0;
                        check(actual[i], vm[i]+delta, 1e-13, "prescribed voltage");
                    }
                }
                const auto& states = *model->ioStatesPtr();
                const scalarField first(states[0]), second(states[1]);
                model->evaluateIonicCurrent((k+1)*dt, vm, observed);
                forAll(states, i)
                {
                    const scalarField& before = i ? second : first;
                    forAll(before, j)
                    {
                        check(states[i][j], before[j], 0, "current-only evaluation");
                    }
                    finite(im[i], "ionic current");
                    finite(observed[i], "recomputed current");
                    if (trace)
                    {
                        trace->write
                        (
                            reinterpret_cast<const char*>(before.cdata()),
                            before.size()*sizeof(scalar)
                        );
                        for (scalar value : {im[i], observed[i], model->step()[i]})
                        {
                            trace->write(reinterpret_cast<const char*>(&value), sizeof(value));
                        }
                    }
                }
            }
        }
    }
}

// Optional same-platform regression capture. Write full-precision values
// without the formatting and rounding of the single-cell text writers.
void nativeTrace(const char* path)
{
    std::ofstream out(path, std::ios::binary);
    for (bool batch : {false, true})
    {
        const dictionary d = settings(batch);
        auto ion = ionicModel::New(d, 1, 1e-6, true);
        auto land = activeTensionModel::New(d, 1);
        land->setElectromechanicalSignalProvider(ion());
        land->validateProvider();
        scalarField vm(1, Zero), im(1, Zero), lambda(1, 1), ta(1, Zero);
        for (label k=0; k<250000; ++k)
        {
            ion->advanceReaction(k*1e-6, 1e-6, vm, im);
            lambda[0] = 1 - 0.08*std::sin((k+1)*1e-3/80);
            land->calculateTension((k+1)*1e-6, 1e-6, lambda, ta);
            if (k%100 != 99) continue;
            const scalarField y(ion->stateVariableValues());
            const auto* states = land->states();
            if (y.size() != 93 || !states || (*states)[0].size() != 6)
            {
                FatalErrorInFunction << "Native state layout" << exit(FatalError);
            }
            const auto write = [&](const scalarField& field)
            {
                for (scalar value : field)
                {
                    if (!std::isfinite(value))
                    {
                        FatalErrorInFunction << "Non-finite trace" << exit(FatalError);
                    }
                }
                out.write
                (
                    reinterpret_cast<const char*>(field.cdata()),
                    field.size()*sizeof(scalar)
                );
            };
            write(y);
            write((*states)[0]);
            write(ta);
            write(im);
        }
    }
    out.close();
    if (!out) FatalErrorInFunction << "Cannot write " << path << exit(FatalError);
}

// Native solvers against the assembled blocks on prescribed inputs.
// Native batched Euler gives the exact stage increment at the first step.
void standalone(bool batch)
{
    const dictionary dict = settings(batch);
    const scalar h = 0.001; // ms
    auto ion = ionicModel::New(dict, 1, h*1e-3, true);
    auto land = activeTensionModel::New(dict, 1);
    driver ca;
    land->setElectromechanicalSignalProvider(ca);
    land->validateProvider();
    const auto& im = *ion->cellOde();
    const auto& tm = *land->cellOde();
    const dictionary reference = settings(false);
    cellIntegrationGroup ep({&im}, reference.subDict("ODESolver"));
    cellOdeLayout prescribed = stretched();
    prescribed.prescribed |= couplingSignalBit(CouplingSignal::CAI);
    cellIntegrationGroup at({&tm}, reference.subDict("ODESolver"), prescribed);
    ep.inputs(0).stimulated = true;
    at.inputs(0).prescribed[CouplingSignal::CAI] = ca.signal(0, CouplingSignal::CAI);
    scalarField vm(1, Zero), current(1, Zero), lambda(1, 1), ta(1, Zero);
    scalarField expectedI(ep.states()), expectedT(at.states());
    if (batch)
    {
        scalarField ri(ep.nEqns()), rt(at.nEqns());
        ep.derivatives(0, ep.states(), ri);
        at.derivatives(0, at.states(), rt);
        expectedI += h*ri;
        expectedT += h*rt;
    }
    else
    {
        ep.advance(0, h);
        at.advance(0, h);
        expectedI = ep.states();
        expectedT = at.states();
    }
    ion->advanceReaction(0, h*1e-3, vm, current);
    land->calculateTension(h*1e-3, h*1e-3, lambda, ta);
    scalarField actualI(ep.nEqns()), actualT(at.nEqns());
    im.initialiseCell(0, actualI.data(), 0);
    tm.initialiseCell(0, actualT.data(), 0);
    forAll(actualI, i) check(actualI[i], expectedI[i], 1e-10, "native ionic");
    forAll(actualT, i) check(actualT[i], expectedT[i], 1e-10, "native tension");
}

// Land et al. (2017) at unit stretch and fixed calcium relaxes to
// TRPN = x/(1 + x) with x = (Cai/0.805 uM)^2.
void troponinSteadyState(bool batch)
{
    dictionary d = settings(batch, false);
    d.remove("initialStates");
    d.set("activeTensionModel", word(batch ? "LandNiedererBatched" : "LandNiederer"));
    auto land = activeTensionModel::New(d, 1);
    cellOdeLayout layout = stretched();
    layout.prescribed |= couplingSignalBit(CouplingSignal::CAI);
    cellIntegrationGroup g({land->cellOde()}, d.subDict("ODESolver"), layout);
    const scalar cai = 0.0007;
    g.inputs(0).prescribed[CouplingSignal::CAI] = cai;
    g.advance(0, 200);
    const label j = land->stateVariableNames().find("TRPN");
    if (j < 0) FatalErrorInFunction << "No TRPN state" << exit(FatalError);
    const scalar x = sqr(1000*cai/0.805);
    check(g.states()[j], x/(1 + x), 1e-7, "isometric troponin occupancy");
}

// Compare paired derivatives on an identical trial state. The independently
// paced native buffer stays at unit length. The sum must be invariant even
// when stretch changes the Land rate, and the trial must leave no history.
void balance(bool batch)
{
    const dictionary d = settings(batch, false);
    auto ion = ionicModel::New(d, 1, 1e-5, true);
    auto land = activeTensionModel::New(d, 1);
    const auto* im = ion->cellOde();
    const auto* tm = land->cellOde();
    cellOdeLayout layout = stretched();
    layout.exchanges = couplingSignalBit(CouplingSignal::TROPONIN_BINDING_RATE);
    cellIntegrationGroup on({im, tm}, d.subDict("ODESolver"), layout),
        off({im, tm}, d.subDict("ODESolver"), stretched());
    const wordList names = ion->stateVariableNames();
    const label ca = names.find("cai"), bound = names.find("buffers_TnClow");
    if (ca < 0 || bound < 0) FatalErrorInFunction << "Buffer layout" << exit(FatalError);
    const label theta = im->cellSize(layout.exchanges); // Land occupancy is first
    scalarField y(on.states()), z(off.states());
    scalarField a(on.nEqns()), b(off.nEqns()), again(on.nEqns());
    on.derivatives(0, y, a);
    off.derivatives(0, z, b);
    check(a[ca], b[ca], 1e-13, "isometric calcium");
    const scalarField initial(a);
    y[ca] = z[ca] = 0.0007;
    for (scalar stretch : {0.92, 1.08})
    {
        on.inputs(0).prescribed[CouplingSignal::STRETCH] = off.inputs(0).prescribed[CouplingSignal::STRETCH] = stretch;
        on.derivatives(1, y, a);
        off.derivatives(1, z, b);
        check(a[theta], b[theta+1], 1e-13, "same-stage occupancy");
        check(a[bound], 0.07*a[theta], 1e-13, "bound pool");
        check(a[ca]+a[bound], b[ca]+b[bound], 1e-13, "exchange balance");
        if (mag(a[ca]-b[ca]) < 1e-7)
        {
            FatalErrorInFunction << "Missing stretch response" << exit(FatalError);
        }
    }
    on.inputs(0).prescribed[CouplingSignal::STRETCH] = 1;
    on.derivatives(0, on.states(), again);
    forAll(initial, i) check(again[i], initial[i], 0, "discarded trial");
}

scalar coupled(bool feedback)
{
    const dictionary s = settings(false), b = settings(true, false);
    auto ion = ionicModel::New(s, 1, 1e-5, true);
    auto land = activeTensionModel::New(s, 1);
    auto ions = ionicModel::New(b, 3, 1e-5, true);
    auto lands = activeTensionModel::New(b, 3);
    const auto* im = ion->cellOde();
    const auto* tm = land->cellOde();
    cellOdeLayout layout = stretched();
    if (feedback) layout.exchanges = couplingSignalBit(CouplingSignal::TROPONIN_BINDING_RATE);
    cellIntegrationGroup reversed({tm, im}, s.subDict("ODESolver"), layout);
    cellIntegrationGroup resumed({im, tm}, s.subDict("ODESolver"), layout);
    layout.storage = {ion->cellStorage(layout.exchanges), land->cellStorage(layout.exchanges)};
    cellIntegrationGroup one({im, tm}, s.subDict("ODESolver"), layout);
    layout.storage = {ions->cellStorage(layout.exchanges), lands->cellStorage(layout.exchanges)};
    layout.lanes = 3;
    cellIntegrationGroup many
    (
        {ions->cellOde(),
         lands->cellOde()}, b.subDict("ODESolver"), layout
    );
    check(one.nEqns(), feedback ? 93 : 94, 0, "combined state size");
    const label n = im->cellSize(layout.exchanges);
    scalar peak = 0;
    for (label k=0; k<2500; ++k)
    {
        const scalar t = 0.1*k;
        cellOdeInputs input;
        input.stimulated = k < 10;
        input.prescribed[CouplingSignal::STRETCH] = 1 - 0.08*std::sin(t/80);
        input.prescribed[CouplingSignal::STRETCH_RATE] = -0.001*std::cos(t/80);
        one.inputs(0) = reversed.inputs(0) = input;
        for (label j=0; j<3; ++j) many.inputs(j) = input;
        // Change only a neighbour. The first two lanes must stay identical.
        many.inputs(2).stimulated = k >= 210 && k < 220;
        if (k == 1250)
        {
            resumed.restorePoint
            (
                0, many.acceptedPoint(1), many.stepEstimate(1)
            );
        }
        if (k >= 1250)
        {
            resumed.inputs(0) = input;
            resumed.advance(t, t+0.1);
        }
        one.advance(t, t+0.1);
        reversed.advance(t, t+0.1);
        many.advance(t, t+0.1);
        forAll(one.states(), i)
        {
            if (k >= 1250)
            {
                check(one.states()[i], resumed.states()[i], 0, "restart");
            }
            check(one.states()[i], reversed.states()[i<n ? i+6 : i-n], 1e-10, "order");
            for (label j=0; j<2; ++j)
            {
                check(one.states()[i], many.states(j)[i], 0, "batch");
            }
        }
        const auto out = one.output(0, t+0.1);
        check(out[CouplingSignal::ACTIVE_TENSION], many.output(0, t+0.1)[CouplingSignal::ACTIVE_TENSION], 1e-10, "tension");
        peak = max(peak, out[CouplingSignal::ACTIVE_TENSION]);
    }
    Info<< "Feedback " << feedback << " peak tension " << peak << " kPa" << nl;
    return peak;
}
}

int main(int argc, char** argv)
{
    if (argc == 3 && string(argv[1]) == "--native-trace")
    {
        nativeTrace(argv[2]);
        return 0;
    }
    if (argc == 3 && string(argv[1]) == "--voltage-trace")
    {
        std::ofstream out(argv[2], std::ios::binary);
        voltagePolicies(false, &out);
        voltagePolicies(true, &out);
        out.close();
        return out ? 0 : 1;
    }
    if (argc != 1) return 2;
    integrationSettings();
    standaloneAdaptive();
    voltagePolicies(false);
    voltagePolicies(true);
    assembledFamilies();
    compositeReaction();
    regionalInitialStates(false);
    regionalInitialStates(true);
    pacingTolerance();
    invalidAssemblies();
    executionCompatibility();
    independentSubsteps("euler");
    independentSubsteps("rushLarsen");
    selectedModels(false);
    selectedModels(true);
    adaptiveSlices();
    providerChecks();
    for (bool feedback : {false, true})
    {
        compositeCoupling(false, false, feedback);
        compositeCoupling(true, false, feedback);
        compositeCoupling(true, true, feedback);
        reactionBoundary(false, false, feedback);
        reactionBoundary(true, false, feedback);
        reactionBoundary(true, true, feedback);
        nativeRanges("euler", feedback);
        nativeRanges("rushLarsen", feedback);
        fixedStages("euler", feedback);
        fixedStages("rushLarsen", feedback);
    }
    standalone(false);
    standalone(true);
    balance(false);
    balance(true);
    troponinSteadyState(false);
    troponinSteadyState(true);
    const scalar off = coupled(false);
    const scalar on = coupled(true);
    if (off <= 0 || on <= 0 || mag(off-on) < 1e-4) return 1;
    Info<< "Cell ODE parity passed" << endl;
    return 0;
}
