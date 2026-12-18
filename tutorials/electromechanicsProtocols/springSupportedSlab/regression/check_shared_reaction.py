"""Verify the assembled reaction through single-cell and myocardial solvers."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import shutil
import subprocess

import numpy as np

SLAB = Path(__file__).resolve().parents[1]
SINGLE = SLAB.parents[1] / "electrophysiologyProtocols/singleCell"


def reject_partial_restart(case, time):
    files = list((case / time).rglob("*State"))
    if len(files) != 2:
        raise RuntimeError(f"Expected a pair of checkpoints in {case}, got {files}")
    outputs = {p: p.read_bytes() for p in (case / "postProcessing").glob("*.txt")}
    for path in files:
        hidden = path.with_suffix(".missing")
        path.rename(hidden)
        try:
            result = subprocess.run(["cardiacFoam"], cwd=case, text=True,
                                    stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        finally:
            hidden.rename(path)
        if any(p.read_bytes() != data for p, data in outputs.items()):
            raise RuntimeError(f"Rejected restart changed output in {case}")
        missing = "active tension" if "Land" in path.name else "ionic"
        if not result.returncode or f"Incomplete coupled restart. Missing {missing}" not in result.stdout:
            raise RuntimeError(f"Expected missing {path.name} rejection in {case}\n{result.stdout[-600:]}")


def run(root, kind, backend, feedback, *, long=False, substeps=10, pace_amplitude=None,
        pace_tolerance=None, tnnp=None):
    family = "TNNP" if tnnp else "TWorld"
    calcium = "Ca_i" if tnnp else "cai"
    tension = tnnp or "LandNiedererTWorld"
    paced = kind == "paced"
    batch = backend != "scalar"
    single = kind == "single"
    case = root / kind / backend / ("on" if feedback else "off")
    case.mkdir(parents=True)
    source = SINGLE if single else SLAB
    for folder in (["system", "constant"] if single else ["system", "constant", "0/solid"]):
        shutil.copytree(source / folder, case / folder,
                        ignore=shutil.ignore_patterns("polyMesh", "*.withDefaultValues"))
    shutil.copy2(source / "Allrun", case)

    def edit(path, old, new):
        f = case / path
        text = f.read_text()
        if old not in text:
            raise ValueError(f"{old!r} missing in {f}")
        f.write_text(text.replace(old, new))

    config = "constant/electroProperties" if single else "constant/electroMechanicalProperties"
    with (case / config).open("a") as out:
        out.write("\nbatchSize 7;\n")
    with (case / "constant/activeTensionProperties").open("a") as out:
        out.write(f"\ntroponinFeedback {'yes' if feedback else 'no'};\n")
    ionic = case / ("constant/ionicProperties" if single else "constant/electro/ionicProperties")
    fixed = backend in ("euler", "rushLarsen")
    ode = (f"solver {backend}; substeps {substeps};" if fixed
           else "solver RKF45; absTol 1e-8; relTol 1e-6;")
    ionic.write_text(ionic.read_text().split("ionicModel", 1)[0] + f"""
ionicModel {family}{"compactBatched" if batch else ""};
tissue endocardialCells;
sex neutral;
ODESolver {{ {ode} }}
outputVariables {{ export (Vm {calcium}); }}
""")
    if kind in ("composite", "compositeParallel"):
        # Identical member properties make the unsplit slab a direct reference.
        # Exercise replacement of an inherited adaptive solver by fixed members.
        override = ""
        if fixed:
            override = f"ODESolver {{ {ode} }}"
            edit(ionic.relative_to(case), override, "ODESolver { solver RKF45; absTol 1e-8; }")
        model = family + ("compactBatched" if batch else "")
        edit(ionic.relative_to(case),
             f"ionicModel {model};\ntissue endocardialCells;\nsex neutral;",
             f"""ionicModels
{{
    inner {{ field t; range (0 0.49); ionicModel {model}; tissue endocardialCells; sex neutral; {override} }}
    outer {{ field t; range (0.50 1); ionicModel {model}; tissue endocardialCells; sex neutral; {override} }}
}}""")
    if kind in ("heterogeneous", "parallel"):
        source_dict = (source / "constant/electro/ionicProperties").read_text()
        with ionic.open("a") as out:
            out.write(source_dict[source_dict.index("ionicHeterogeneity"):
                                  source_dict.index("outputVariables")])
    if kind in ("parallel", "compositeParallel"):
        for region in ("", "electro/", "solid/"):
            decomp = f"system/{region}decomposeParDict"
            edit(decomp, "numberOfSubdomains  6;", "numberOfSubdomains  2;")
            if region:
                edit(decomp, "(6 1 1)", "(2 1 1)")
    if fixed:
        path = case / "constant/activeTensionProperties"
        head, body = path.read_text().split("ODESolver", 1)
        path.write_text(head + "ODESolver { solver euler; }" + body.split("}", 1)[1])
    edit("constant/activeTensionProperties", "LandNiedererTWorld;",
         tension + ("Batched;" if batch else ";"))
    if not single and tension == "LandNiederer":
        # A small balanced crossbridge population keeps the initial solid
        # load above roundoff without changing the solid convergence criteria.
        with (case / "constant/activeTensionProperties").open("a") as out:
            out.write("\ninitialStates { XS 1e-5; TmBlocked 0.99999; }\n")
    if single and tension == "NashPanfilov":
        edit("constant/activeTensionProperties", "AV_Ta", "Ta")
    if single:
        # Sample every step to compare identical times across restart.
        edit(config, "writeFrequency  0.001;", "writeFrequency  0;")
        edit("system/controlDict", "writeInterval   100000000;", "writeInterval   0.02;")
        edit(config, "stim_start      20;", "stim_start      1;")
        duration = "1" if long else "0.04"
        edit("system/controlDict", "endTime        2;", f"endTime        {duration};")
        if long:
            edit("system/controlDict", "writeInterval   0.02;", "writeInterval   0.5;")
        edit("system/controlDict", "deltaT         1e-6;", "deltaT         1e-5;")
    else:
        edit("system/blockMeshDict", "(40 6 14)", "(10 2 4)")
        # Write the ionic fields at probe times, every 20 steps.
        if long and (kind == "monodomain" or paced):
            edit("system/caseParameters", "1e-05;", "5e-05;")
            edit("system/controlDict", "writeInterval   0.01;", "writeInterval   0.001;")
        else:
            edit("system/caseParameters", "0.25;", "0.002;")
            edit("system/controlDict", "writeInterval   0.01;", "writeInterval   0.0002;")
        edit("system/Vmprobes", "    Vm\n", "    Vm\n    ionicCurrent\n")
        edit("system/CaiProbes", "Ca_i", calcium)
        edit("system/Taprobes", "    lambda", "    F")
        if paced:
            # Exercise joint convergence and restart with a short slab run.
            (case / "constant/electro/prePacingProperties").write_text("""
FoamFile
{
    version 2.0;
    format ascii;
    class dictionary;
    object prePacingProperties;
}
deltaT 0.0001;
tolerance 0.05;
minBeats 2;
maxBeats 150;
singleCellStimulus
{
    stim_start 1;
    stim_duration 1;
    stim_amplitude 60;
    stim_period_S1 1000;
    stim_period_S2 0;
    nstim2 0;
}
""")
            if pace_amplitude is not None:
                protocol = "constant/electro/prePacingProperties"
                entry = "" if pace_tolerance is None else f"tolerance {pace_tolerance};"
                edit(protocol, "tolerance 0.05;", entry)
                edit(protocol, "maxBeats 150;", "maxBeats 3000;")
                edit(protocol, "stim_amplitude 60;", f"stim_amplitude {pace_amplitude};")
            edit("system/controlDict", "writePrecision  6;", "writePrecision  17;")
            edit("constant/solid/solidProperties",
                 "predictor       false;", "predictor       false;\n    restart yes;")
        if kind == "bidomain":
            prop = "constant/electro/myocardiumProperties"
            edit(prop, "myocardiumModel     monodomain;", "myocardiumModel     bidomain;")
            edit(prop, "conductivity [", """conductivityExtracellular [ -1 -3 3 0 0 2 0 ] (0.08 0 0 0.08 0 0.04);
conductivityIntracellular [""")
            edit(prop, "explicit;", """implicit;
timeCouplingScheme sbdf2;
phiERefPoint (0.001 0.00075 0.000875);
phiEReferenceValue 0;""")
            edit("system/electro/fvSolution", "psi|psiFinal", "phiE|phiEFinal")
            edit("system/electro/fvSolution", "Vm|psi", "Vm|phiE")
    with (case / "run.log").open("w") as log:
        parallel = kind in ("parallel", "compositeParallel")
        command = ["./Allrun"] + (["parallel"] if parallel else [])
        subprocess.run(command, cwd=case, stdout=log, stderr=subprocess.STDOUT, check=True)
    text = (case / "log.cardiacFoam").read_text()
    if (text.count("Shared cellular reaction:") != 1 + int(paced)
            or f"troponin feedback {'yes' if feedback else 'no'}" not in text
            or "End" not in text):
        raise RuntimeError(case)
    if paced and (text.count("prePaceToConvergence:") < 1
                  or text.count(" converged after ") != 2
                  or text.count("prePacing: seeded region") != 1):
        raise RuntimeError(f"Expected one joint pacing pass in {case}")
    folder = case / "postProcessing"
    if single:
        paths = sorted(folder.glob("*.txt"))
    else:
        paths = [folder / p for p in ("Vmprobes/electro/0/Vm", "Vmprobes/electro/0/ionicCurrent",
                                      f"CaiProbes/electro/0/{calcium}",
                                      "Taprobes/solid/0/Ta")]
    if len(paths) < 2:
        raise RuntimeError(case)
    traces = [np.loadtxt(p, comments="#", skiprows=int(single)) for p in paths]
    for trace in traces:
        if trace.ndim != 2 or not np.isfinite(trace).all() or not np.ptp(trace[:, 1:]):
            raise ValueError(case)
    if long and (kind == "monodomain" or paced):
        for trace in traces:
            np.testing.assert_allclose(trace[-1, 0], 0.25)
    if single:
        if long:
            for trace in traces:
                np.testing.assert_equal(len(trace), 100000)
                np.testing.assert_allclose(trace[-1, 0], 1)
            return traces
        (case / "0.04").rename(case / "reference")
        edit("system/controlDict", "startFrom       startTime;", "startFrom       latestTime;")
        if feedback and backend in ("scalar", "batch"):
            reject_partial_restart(case, "0.02")
        with (case / "restart.log").open("w") as log:
            subprocess.run(["cardiacFoam"], cwd=case, stdout=log,
                           stderr=subprocess.STDOUT, check=True)
        for path, full in zip(paths, traces):
            replay = np.loadtxt(path, skiprows=1)
            if len(full) != 4000 or len(replay) != 2000:
                raise ValueError(f"Unexpected restart interval in {path}")
            np.testing.assert_array_equal(replay[:, 0], full[2000:, 0])
            np.testing.assert_allclose(replay[:, 1:], full[2000:, 1:], rtol=1e-6, atol=2e-7)
    if paced and not long:
        (case / "0.002").rename(case / "reference")
        edit("system/controlDict", "startFrom       startTime;", "startFrom       latestTime;")
        # The solid reads its prescribed fibre fields from the start time.
        for name in ("f0", "f0f"):
            shutil.copy2(case / "0/solid" / name, case / "0.0018/solid" / name)
        reject_partial_restart(case, "0.0018")
        log_path = case / "restart.log"
        with log_path.open("w") as log:
            subprocess.run(["cardiacFoam"], cwd=case, stdout=log,
                           stderr=subprocess.STDOUT, check=True)
        if "prePaceToConvergence:" in log_path.read_text() or not (case / "0.002").exists():
            raise RuntimeError(f"Unexpected restart behaviour in {case}")
        for path, full in zip(paths, traces):
            replay = np.loadtxt(path.parent.parent / "0.0018" / path.name, ndmin=2)
            np.testing.assert_allclose(replay[-1], full[-1], rtol=1e-5, atol=1e-7)
    return traces


def refinement(root, reference):
    # Compare Vm, calcium and tension on the same output grid.
    def errors(job):
        method, count = job
        traces = run(root / str(count), "single", method, True, long=True, substeps=count)
        for actual, expected in zip(traces, reference):
            np.testing.assert_array_equal(actual[:, 0], expected[:, 0])
        return np.concatenate([np.max(np.abs(a[:, 1:] - b[:, 1:]), axis=0)
                               for a, b in zip(traces, reference)])

    methods = ("euler", "rushLarsen")
    counts = (2, 4, 8)
    jobs = [(method, count) for method in methods for count in counts]
    with ThreadPoolExecutor(max_workers=4) as pool:
        results = dict(zip(jobs, pool.map(errors, jobs)))
    for method in methods:
        diffs = np.array([results[method, count] for count in counts])
        print(method, counts, "max absolute errors in Vm, calcium and Ta", diffs)
        if not np.all(np.diff(diffs, axis=0) < 0):
            raise ValueError(f"{method} failed to refine toward RKF45")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("destination", type=Path)
    mode = parser.add_mutually_exclusive_group()
    parser.add_argument("--long", action="store_true",
                        help="Run 250 ms slabs, plus one cycle and step refinement if unpaced")
    mode.add_argument("--tnnp", choices=("LandNiederer", "NashPanfilov"),
                      help="Check one-way TNNP coupling with this tension model")
    mode.add_argument("--parallel", action="store_true",
                      help="Check heterogeneous scalar and batched slabs on one and two ranks")
    mode.add_argument("--pace-amplitude", type=float,
                      help="Test joint pre-pacing with this stimulus amplitude")
    parser.add_argument("--pace-tolerance", type=float,
                        help="Override the default relative tolerance for --pace-amplitude")
    args = parser.parse_args()
    if (args.parallel or args.tnnp) and args.long:
        parser.error("--long cannot be combined with --parallel or --tnnp")
    if args.pace_tolerance is not None and args.pace_amplitude is None:
        parser.error("--pace-tolerance requires --pace-amplitude")
    root = args.destination.resolve()
    root.mkdir(parents=True)
    if args.parallel:
        for pair in (("heterogeneous", "parallel"), ("composite", "compositeParallel")):
            reference = None
            for kind in pair:
                for backend in ("scalar", "batch"):
                    traces = run(root, kind, backend, True)
                    if reference is None:
                        reference = traces
                    for actual, expected in zip(traces, reference):
                        np.testing.assert_allclose(actual, expected, rtol=1e-5, atol=1e-7)
                    print(kind, backend, "parity passed")
        raise SystemExit(0)
    kinds = ("single", "monodomain", "bidomain", "composite")
    cases = [(kind, backend, feedback) for kind in kinds
             for backend in ("scalar", "batch")
             for feedback in ((False, True) if kind == "single" else (True,))]
    cases += [(kind, backend, True) for kind in kinds for backend in ("euler", "rushLarsen")]
    cases += [("paced", backend, True) for backend in ("scalar", "batch")]
    if args.long:
        cases = [(kind, backend, feedback) for kind in ("single", "monodomain")
                 for backend in ("scalar", "batch") for feedback in (False, True)]
    if args.pace_amplitude is not None:
        cases = [("paced", backend, True) for backend in ("scalar", "batch")]

    if args.tnnp:
        cases = [(kind, backend, False) for kind in ("single", "monodomain")
                 for backend in ("scalar", "batch", "euler", "rushLarsen")]

    def execute(job):
        return run(root, *job, long=args.long, pace_amplitude=args.pace_amplitude,
                   pace_tolerance=args.pace_tolerance, tnnp=args.tnnp)

    with ThreadPoolExecutor(max_workers=4) as pool:
        results = dict(zip(cases, pool.map(execute, cases)))
    for (kind, backend, feedback), traces in results.items():
        if kind == "composite":
            for a, b in zip(traces, results["monodomain", backend, feedback]):
                np.testing.assert_allclose(a, b, atol=1e-7, rtol=1e-6)
            print(kind, backend, "split/unsplit parity passed")
        if backend == "batch":
            for a, b in zip(traces, results[kind, "scalar", feedback]):
                np.testing.assert_allclose(a, b, atol=1e-7, rtol=1e-6)
            print(kind, feedback, "scalar/batch parity passed")
        elif backend != "scalar":
            print(kind, backend, "fixed-step run passed")
    if args.tnnp or args.pace_amplitude is not None:
        raise SystemExit(0)
    if np.array_equal(results["single", "scalar", False][0], results["single", "scalar", True][0]):
        raise ValueError("feedback had no effect")
    if args.long:
        refinement(root, results["single", "scalar", True])
