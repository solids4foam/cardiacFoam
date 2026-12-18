"""Run small single-cell and myocardial cases through the coupled reaction."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import shutil
import subprocess

import numpy as np

SLAB = Path(__file__).resolve().parents[1]
SINGLE = SLAB.parents[1] / "electrophysiologyProtocols/singleCell"


def run(root, kind, backend, feedback):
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
        out.write(f"\ntroponinFeedback {'yes' if feedback else 'no'};\nbatchSize 7;\n")
    ionic = case / ("constant/ionicProperties" if single else "constant/electro/ionicProperties")
    ionic.write_text(ionic.read_text().split("ionicModel", 1)[0] + f"""
ionicModel {"TWorldcompactBatched" if batch else "TWorld"};
tissue endocardialCells;
sex neutral;
solver RKF45;
absTol 1e-8;
relTol 1e-6;
outputVariables {{ export (Vm cai); }}
""")
    if backend in ("euler", "rushLarsen"):
        with ionic.open("a") as out:
            out.write(f"\nbatchedIntegrator {backend};\nbatchedSubsteps 10;\n")
    if batch:
        edit("constant/activeTensionProperties", "LandNiedererTWorld;",
             "LandNiedererTWorldBatched;")
    if single:
        # Sample every step to compare identical times across restart.
        edit(config, "writeFrequency  0.001;", "writeFrequency  0;")
        edit("system/controlDict", "writeInterval   100000000;", "writeInterval   0.02;")
        edit(config, "stim_start      20;", "stim_start      1;")
        edit("system/controlDict", "endTime        2;", "endTime        0.04;")
        edit("system/controlDict", "deltaT         1e-6;", "deltaT         1e-5;")
    else:
        edit("system/blockMeshDict", "(40 6 14)", "(10 2 4)")
        edit("system/caseParameters", "0.25;", "0.002;")
        # Export ionic fields at probe times so calcium is sampled after the reaction.
        edit("system/controlDict", "writeInterval   0.01;", "writeInterval   0.0002;")
        edit("system/Vmprobes", "    Vm\n", "    Vm\n    ionicCurrent\n")
        edit("system/CaiProbes", "Ca_i", "cai")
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
        subprocess.run(["./Allrun"], cwd=case, stdout=log, stderr=subprocess.STDOUT, check=True)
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
                                      "CaiProbes/electro/0/cai",
                                      "Taprobes/solid/0/Ta")]
    if len(paths) < 2:
        raise RuntimeError(case)
    traces = [np.loadtxt(p, comments="#", skiprows=int(single)) for p in paths]
    for trace in traces:
        if trace.ndim != 2 or not np.isfinite(trace).all() or not np.ptp(trace[:, 1:]):
            raise ValueError(case)
    if single:
        (case / "0.04").rename(case / "reference")
        edit("system/controlDict", "startFrom       startTime;", "startFrom       latestTime;")
        with (case / "restart.log").open("w") as log:
            subprocess.run(["cardiacFoam"], cwd=case, stdout=log,
                           stderr=subprocess.STDOUT, check=True)
        for path, full in zip(paths, traces):
            replay = np.loadtxt(path, skiprows=1)
            if len(full) != 4000 or len(replay) != 2000:
                raise ValueError(f"Unexpected restart interval in {path}")
            np.testing.assert_array_equal(replay[:, 0], full[2000:, 0])
            np.testing.assert_allclose(replay[:, 1:], full[2000:, 1:], rtol=1e-6, atol=2e-7)
    if paced:
        (case / "0.002").rename(case / "reference")
        edit("system/controlDict", "startFrom       startTime;", "startFrom       latestTime;")
        # The solid reads its prescribed fibre fields from the start time.
        for name in ("f0", "f0f"):
            shutil.copy2(case / "0/solid" / name, case / "0.0018/solid" / name)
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


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("destination", type=Path)
    root = parser.parse_args().destination.resolve()
    root.mkdir(parents=True)
    kinds = ("single", "monodomain", "bidomain")
    cases = [(kind, backend, feedback) for kind in kinds
             for backend in ("scalar", "batch")
             for feedback in ((False, True) if kind == "single" else (True,))]
    cases += [(kind, backend, True) for kind in kinds for backend in ("euler", "rushLarsen")]
    cases += [("paced", backend, True) for backend in ("scalar", "batch")]
    with ThreadPoolExecutor(max_workers=4) as pool:
        results = dict(zip(cases, pool.map(lambda args: run(root, *args), cases)))
    for (kind, backend, feedback), traces in results.items():
        if backend == "batch":
            for a, b in zip(traces, results[kind, "scalar", feedback]):
                np.testing.assert_allclose(a, b, atol=1e-7, rtol=1e-6)
            print(kind, feedback, "scalar/batch parity passed")
        elif backend != "scalar":
            print(kind, backend, "fixed-step run passed")
    if np.array_equal(results["single", "scalar", False][0], results["single", "scalar", True][0]):
        raise ValueError("feedback had no effect")
