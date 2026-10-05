#!/usr/bin/env python3
"""Prepare or run sequential electrophysiology-only host/CUDA benchmarks."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import statistics
import subprocess
import time

BASE = Path(__file__).resolve().parents[1]
REPO = Path(os.environ.get('CARDIAC_STUDY_REPO', str(BASE.parents[2])))
MESHES = {"small": (100, 15, 1), "large": (350, 150, 1)}
MODEL_TISSUES = {"TNNPcompactBatched": "epicardialCells",
                "TWorldcompactBatched": "epicardialCells",
                "GaurcompactBatched": "myocyte",
                "BuenoOroviocompactBatched": "epicardialCells"}


def command(argv, case, env, log):
    env = dict(env, PWD=str(case))
    with (case / log).open("w") as stream:
        started = time.perf_counter()
        subprocess.run(argv, cwd=case, env=env, stdout=stream,
                       stderr=subprocess.STDOUT, check=True)
        return time.perf_counter() - started


def set_entry(path, key, value):
    text, count = re.subn(rf"(?m)^(\s*{re.escape(key)}\s+)[^;]+;",
                          lambda m: m[1] + str(value) + ";", path.read_text())
    if count != 1:
        raise ValueError(f"expected one {key} entry in {path}, got {count}")
    path.write_text(text)


def case_inputs(dst, mesh, duration, args, profile=False):
    dst.mkdir(parents=True)
    for directory in ("constant", "system"):
        shutil.copytree(BASE / directory, dst / directory,
                        ignore=shutil.ignore_patterns("polyMesh"))
    block = dst / "system/blockMeshDict"
    nx, ny, nz = MESHES[mesh]
    block.write_text(block.read_text().replace("(100 15 1)", f"({nx} {ny} {nz})"))
    control = dst / "system/controlDict"
    for key, value in (("endTime", duration), ("deltaT", args.dt),
                       ("writeInterval", duration), ("writePrecision", 15)):
        set_entry(control, key, value)
    if profile:
        with control.open("a") as stream:
            stream.write("\nprofiling { active true; }\n")
    props = dst / "constant/electroProperties"
    set_entry(props, "batchedSubsteps", args.substeps)
    set_entry(props, "batchedIntegrator", args.integrator)
    set_entry(props, "ionicModel", args.ionic_model)
    set_entry(props, "tissue", args.tissue)
    props.write_text(props.read_text().replace(
        "monodomainSolverCoeffs\n{",
        "monodomainSolverCoeffs\n{\n    timeCouplingScheme " + args.time_coupling_scheme + ";"))
    if f"timeCouplingScheme {args.time_coupling_scheme};" not in props.read_text():
        raise ValueError("could not configure timeCouplingScheme")
    if args.ionic_model == "BuenoOroviocompactBatched":
        enabled = getattr(args, "bueno_euler_fusion", "off") == "on"
        props.write_text(props.read_text().replace(
            "monodomainSolverCoeffs\n{",
            "monodomainSolverCoeffs\n{\n    batchedEulerFusion " + ("true" if enabled else "false") + ";"))
    return dst


def read_phase_profile(path, prefix="cardiac::"):
    result = {}
    for block in re.findall(r"trigger\d+\s*\{([^{}]*)\}", path.read_text()):
        description = re.search(r'description\s+"([^";]+)"\s*;', block)
        if description and description[1].startswith(prefix):
            values = {}
            for key in ("calls", "totalTime", "childTime"):
                values[key] = float(re.search(rf"\b{key}\s+([^;]+);", block)[1])
            result[description[1]] = values
    return result


def phase_profile(case, steps, scheme):
    files = list(case.glob("*/uniform/profiling"))
    if len(files) != 1:
        raise RuntimeError(f"expected one phase profile in {case}")
    result = read_phase_profile(files[0])
    if result.get("cardiac::ionic.advance", {}).get("calls") != steps:
        raise RuntimeError(f"unexpected ionic advance count: {result}")
    refresh = result.get("cardiac::ionic.refresh", {}).get("calls", 0)
    if refresh != (steps if scheme == "sbdf2" else 0):
        raise RuntimeError(f"unexpected ionic refresh count: {result}")
    return result


def verify(case, mode):
    log = (case / "log.cardiacFoam").read_text()
    if not re.search(r"^End$", log, re.M):
        raise RuntimeError(f"solver did not complete: {case}")
    device = "using CUDA device" in log
    if device != (mode == "cuda"):
        raise RuntimeError(f"unexpected backend dispatch: {case}")


def scalar_field(path, cells):
    import numpy as np
    text = path.read_text()
    match = re.search(r"internalField\s+nonuniform\s+List<scalar>\s+(\d+)\s*\((.*?)\)", text, re.S)
    if match:
        result = np.fromstring(match[2], sep=" ")
        if len(result) != int(match[1]):
            raise ValueError(f"invalid field length: {path}")
    else:
        match = re.search(r"internalField\s+uniform\s+([-+0-9.eE]+)\s*;", text)
        if not match:
            raise ValueError(f"unsupported field: {path}")
        result = np.full(cells, float(match[1]))
    if len(result) != cells or not np.isfinite(result).all():
        raise ValueError(f"invalid field: {path}")
    return result


def parity(host, cuda, cells):
    import numpy as np
    ht = sorted((p for p in host.iterdir() if p.is_dir() and re.fullmatch(r"[0-9.eE+-]+", p.name)), key=lambda p: float(p.name))[-1]
    ct = cuda / ht.name
    results = {}
    for field, atol, rtol in (("Vm", 1e-10, 1e-8), ("ionicCurrent", 1e-8, 1e-7), ("activationTime", 1e-10, 0)):
        a, b = scalar_field(ht / field, cells), scalar_field(ct / field, cells)
        error = np.abs(a-b)
        results[field] = {"max_abs": float(error.max()), "atol": atol, "rtol": rtol,
                          "passed": bool((error <= atol + rtol*np.abs(a)).all())}
    if not all(v["passed"] for v in results.values()):
        raise RuntimeError(f"host/CUDA parity failed: {results}")
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--meshes", nargs="+", choices=MESHES, default=["small", "large"])
    parser.add_argument("--duration", type=float, default=0.002)
    parser.add_argument("--dt", type=float, default=2e-6)
    parser.add_argument("--substeps", type=int, default=5)
    parser.add_argument("--integrator", choices=["euler", "rushLarsen"], default="rushLarsen")
    parser.add_argument("--ionic-model", choices=MODEL_TISSUES,
                        default="TNNPcompactBatched")
    parser.add_argument("--bueno-euler-fusion", choices=["on", "off"], default="off")
    parser.add_argument("--tissue", help="model-specific tissue; defaults to the model's benchmark tissue")
    parser.add_argument("--time-coupling-scheme", choices=["godunov", "sbdf2"], default="godunov")
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--profile-steps", type=int, default=250)
    parser.add_argument("--run", action="store_true", help="run prepared cases in this invocation")
    parser.add_argument("--nsys", action="store_true", help="trace a separate short CUDA run")
    args = parser.parse_args()
    args.tissue = args.tissue or MODEL_TISSUES[args.ionic_model]
    if args.output.exists():
        parser.error("output must be a new directory; existing results are never overwritten")
    if args.dt <= 0 or args.duration < args.dt or args.substeps < 1 or args.repeats < 1 or args.profile_steps < 1:
        parser.error("timesteps, substeps, repeats and profile steps must be positive")
    if abs(args.duration/args.dt - round(args.duration/args.dt)) > 1e-8:
        parser.error("duration must be an integer multiple of dt")
    if args.nsys and not args.run:
        parser.error("--nsys requires --run")
    args.output = args.output.resolve()
    args.output.mkdir(parents=True)
    metadata = vars(args).copy()
    metadata["output"] = str(args.output)
    metadata["source_commit"] = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=REPO, text=True).strip()
    metadata["source_dirty"] = bool(subprocess.check_output(["git", "status", "--porcelain"], cwd=REPO, text=True).strip())
    metadata["benchmark_script_sha256"] = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    metadata["tracked_diff_sha256"] = hashlib.sha256(subprocess.check_output(["git", "diff", "HEAD"], cwd=REPO)).hexdigest()
    metadata["allocation"] = os.environ.get("CARDIAC_BENCH_ALLOCATION", "unspecified")
    metadata["initial_loadavg"] = os.getloadavg()
    for key in ("WM_PROJECT_VERSION", "FOAM_USER_LIBBIN", "FOAM_USER_APPBIN", "CUDA_VISIBLE_DEVICES"):
        metadata[key] = os.environ.get(key)
    if args.run:
        metadata["gpu"] = subprocess.check_output(["nvidia-smi", "--query-gpu=name,driver_version,memory.total", "--format=csv,noheader"], text=True).strip()
        library = Path(os.environ["FOAM_USER_LIBBIN"]) / "libionicModels.so"
        metadata["ionic_library_sha256"] = hashlib.sha256(library.read_bytes()).hexdigest()
    (args.output / "metadata.json").write_text(json.dumps(metadata, indent=2)+"\n")
    summary = {}
    for mesh in args.meshes:
        cases = {}
        walls = {"host": [], "cuda": []}
        # Alternate backend order between repetitions; discard repetition zero.
        for rep in range(args.repeats + 1):
            for mode in (("host", "cuda") if rep % 2 == 0 else ("cuda", "host")):
                case = case_inputs(args.output / mesh / f"{mode}-{rep}", mesh, args.duration, args)
                cases[mode] = case
                if args.run:
                    env = os.environ.copy()
                    env["OMP_NUM_THREADS"] = "1"
                    if mode == "host":
                        env["CUDA_VISIBLE_DEVICES"] = "-1"
                    command(["blockMesh"], case, env, "log.blockMesh")
                    wall = command(["cardiacFoam"], case, env, "log.cardiacFoam")
                    verify(case, mode)
                    (case / "wall_seconds").write_text(f"{wall:.9f}\n")
                    if rep:
                        walls[mode].append(wall)
            if args.run:
                cells = MESHES[mesh][0]*MESHES[mesh][1]
                comparison = parity(cases["host"], cases["cuda"], cells)
                (args.output / mesh / f"parity-{rep}.json").write_text(json.dumps(comparison, indent=2)+"\n")
        phase = case_inputs(args.output / mesh / "cuda-profile", mesh, args.dt*args.profile_steps, args, profile=True)
        if args.run:
            summary[mesh] = {"wall_seconds": walls, "median_host_seconds": statistics.median(walls["host"]),
                             "median_cuda_seconds": statistics.median(walls["cuda"])}
            summary[mesh]["host_over_cuda"] = summary[mesh]["median_host_seconds"] / summary[mesh]["median_cuda_seconds"]
            command(["blockMesh"], phase, os.environ.copy(), "log.blockMesh")
            env = os.environ.copy()
            env["OMP_NUM_THREADS"] = "1"
            if args.nsys:
                command(["nsys", "profile", "--trace=cuda,nvtx", "--sample=none", "--cpuctxsw=none",
                         "--force-overwrite=false", "--output=trace", "cardiacFoam"], phase, env, "log.cardiacFoam")
                command(["nsys", "export", "--type=sqlite", "--output=trace.sqlite", "trace.nsys-rep"],
                        phase, env, "log.nsys-export")
                for report in ("cuda_api_sum", "cuda_gpu_kern_sum", "cuda_gpu_mem_time_sum", "cuda_gpu_mem_size_sum"):
                    command(["nsys", "stats", "--report", report, "--format", "csv", "trace.sqlite"], phase, env, f"{report}.csv")
            else:
                command(["cardiacFoam"], phase, env, "log.cardiacFoam")
            verify(phase, "cuda")
            phases = phase_profile(phase, args.profile_steps, args.time_coupling_scheme)
            (phase / "phase-summary.json").write_text(json.dumps(phases, indent=2)+"\n")
            # Confirm that enabling phase profiling and tracing preserves the fields.
            control = case_inputs(args.output / mesh / "cuda-profile-control", mesh,
                                  args.dt*args.profile_steps, args)
            command(["blockMesh"], control, env, "log.blockMesh")
            command(["cardiacFoam"], control, env, "log.cardiacFoam")
            verify(control, "cuda")
            profile_parity = parity(control, phase, MESHES[mesh][0]*MESHES[mesh][1])
            summary[mesh]["phases"] = phases
            summary[mesh]["profiling_parity"] = profile_parity
        (args.output / "summary.json").write_text(json.dumps(summary, indent=2)+"\n")
    (args.output / "summary.json").write_text(json.dumps(summary, indent=2)+"\n")
    print(json.dumps({"prepared": str(args.output), "results": summary}, indent=2))


if __name__ == "__main__":
    main()
