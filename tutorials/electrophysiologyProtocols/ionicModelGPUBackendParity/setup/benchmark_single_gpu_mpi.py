#!/usr/bin/env python3
"""Measure a fixed Euler/Godunov workload shared by MPI ranks on one GPU."""

import argparse
import csv
import hashlib
import io
import json
import os
from pathlib import Path
import re
import statistics
import socket
import struct
import subprocess

import numpy as np
import benchmark_gpu as bench
import slurm_cpu_binding as binding


def scalar_list(path):
    text = path.read_text()
    match = re.search(r"\n(\d+)\s*\(([^()]*)\)", text, re.S)
    if not match:
        raise ValueError(f"cannot read ASCII addressing: {path}")
    values = np.fromstring(match[2], sep=" ", dtype=np.int64)
    if len(values) != int(match[1]):
        raise ValueError(f"invalid addressing count: {path}")
    return values


def states(path):
    raw = path.read_bytes()
    magic, version, size, name_size, stride, rows = struct.unpack("<IIIIQQ", raw[:32])
    if (magic, version, size) != (0x43524653, 1, 8):
        raise ValueError(f"unsupported state format: {path}")
    values = np.frombuffer(raw[32+name_size:], dtype="<f8").reshape(rows, stride)
    if not np.isfinite(values).all():
        raise ValueError(f"nonfinite state: {path}")
    return values


def compare_states(reference, case, ranks, model, time_name, cells):
    name = model + "State"
    expected = states(reference / time_name / name)
    actual = np.empty_like(expected)
    addresses = []
    for rank in range(ranks):
        processor = case / f"processor{rank}"
        mapping = scalar_list(processor / "constant/polyMesh/cellProcAddressing")
        local = states(processor / time_name / name)
        if len(mapping) != len(local):
            raise ValueError("state/addressing size mismatch")
        actual[mapping] = local
        addresses.append(mapping)
    if not np.array_equal(np.sort(np.concatenate(addresses)), np.arange(cells)):
        raise ValueError("decomposition does not cover every cell exactly once")
    error = np.abs(actual-expected)
    # Bueno stores normalized u; the other benchmark families store mV.
    # Match the field comparison's 1e-10 V tolerance in model coordinates.
    volts_per_state = 85.7/1000 if model == "BuenoOroviocompactBatched" else 1/1000
    absolute = np.full(expected.shape[1], 1e-12)
    absolute[0] = 1e-10/volts_per_state
    passed = bool((error <= absolute + 1e-10*np.abs(expected)).all())
    if not passed:
        raise RuntimeError(f"MPI ionic-state parity failed: {error.max()}")
    return {"max_abs": float(error.max()), "passed": passed,
            "voltage_max_abs_V": float(error[:, 0].max()*volts_per_state),
            "other_states_max_abs": float(error[:, 1:].max()),
            "voltage_atol_mV": 1e-7, "voltage_atol_V": 1e-10, "voltage_atol_model_units": float(absolute[0]), "other_states_atol": 1e-12, "rtol": 1e-10,
            "cells_per_rank_min": min(map(len, addresses)),
            "cells_per_rank_max": max(map(len, addresses))}


def rank_phases(case, ranks, steps):
    snapshots = []
    for rank in range(ranks):
        folder = case if ranks == 1 else case / f"processor{rank}"
        paths = []
        for path in folder.glob("*/uniform/profiling"):
            try:
                value = float(path.parent.parent.name)
            except ValueError:
                continue
            paths.append((value, path))
        paths.sort()
        if len(paths) != 2:
            raise RuntimeError(f"expected midpoint/final profiles in {folder}")
        first, last = (bench.read_phase_profile(p) for _, p in paths)
        main_first, main_last = (bench.read_phase_profile(p, prefix="")["application::main"] for _, p in paths)
        if last["cardiac::ionic.advance"]["calls"] != steps:
            raise RuntimeError("unexpected ionic advance count")
        delta = {name: {key: values[key]-first[name][key] for key in values}
                 for name, values in last.items()}
        if delta["cardiac::ionic.advance"]["calls"] != steps//2:
            raise RuntimeError("unexpected post-warmup advance count")
        snapshots.append({"rank": rank, "total": last, "second_half": delta,
                          "second_half_elapsed_seconds": main_last["totalTime"]-main_first["totalTime"]})
    names = snapshots[0]["second_half"]
    # Rank sums are CPU work, not elapsed time; retain both for interpretation.
    aggregate = {name: {"max_rank_seconds": max(r["second_half"][name]["totalTime"] for r in snapshots),
                        "sum_rank_seconds": sum(r["second_half"][name]["totalTime"] for r in snapshots)}
                 for name in names}
    return {"ranks": snapshots, "second_half_aggregate": aggregate,
            "max_rank_second_half_elapsed_seconds": max(r["second_half_elapsed_seconds"] for r in snapshots)}


def csv_rows(path, header):
    text = path.read_text()
    return list(csv.DictReader(io.StringIO(text[text.index(header):].strip())))


def validate_reference(metadata, reference):
    """Reuse serial output only for the same workload, GPU and compiled model."""
    for key in ("mesh", "steps", "dt", "substeps", "gpu", "ionic_library_sha256"):
        if metadata[key] != reference[key]:
            raise ValueError(f"serial reference differs in {key}")
    if metadata.get("stimulus_upper_bound") != reference.get("stimulus_upper_bound"):
        raise ValueError("serial reference differs in stimulus_upper_bound")
    if not set(metadata["models"]).issubset(reference["models"]):
        raise ValueError("serial reference does not contain every requested model")
    if 1 not in reference["ranks"] or not reference["run"]:
        raise ValueError("serial reference must contain a completed serial run")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--models", nargs="+", choices=bench.MODEL_TISSUES,
                        default=list(bench.MODEL_TISSUES))
    parser.add_argument("--bueno-euler-fusion", choices=["on", "off"], default="off")
    parser.add_argument("--backend", choices=["cuda", "host"], default="cuda")
    parser.add_argument("--ranks", nargs="+", type=int, default=[1, 4, 16, 24])
    parser.add_argument("--mesh", choices=bench.MESHES, default="large")
    parser.add_argument("--steps", type=int, default=100)
    parser.add_argument("--dt", type=float, default=2e-6)
    parser.add_argument("--substeps", type=int, default=5)
    parser.add_argument("--repeats", type=int, default=1)
    parser.add_argument("--stimulus-upper-bound", type=float,
                        help="set x/y stimulus box upper bound in metres, avoiding cell-centre coincidences")
    parser.add_argument("--skip-warmup", action="store_true",
                        help="omit run-0 when an outer paired campaign controls warmup")
    parser.add_argument("--run", action="store_true")
    parser.add_argument("--nsys", action="store_true")
    parser.add_argument("--serial-reference-root", type=Path,
                        help="reuse a matching completed benchmark's serial output for parity")
    args = parser.parse_args()
    if args.stimulus_upper_bound is not None and (not np.isfinite(args.stimulus_upper_bound) or args.stimulus_upper_bound <= 0):
        parser.error("--stimulus-upper-bound must be positive and finite")
    if args.nsys and args.backend != "cuda":
        parser.error("--nsys requires the CUDA backend")
    args.ranks = sorted(set(args.ranks))
    if args.output.exists(): parser.error("output must be a new directory")
    if min(args.ranks) < 1 or (not args.serial_reference_root and min(args.ranks) != 1) or args.steps < 2 or args.steps%2 or args.dt <= 0 or args.substeps < 1 or args.repeats < 1:
        parser.error("require a serial reference or rank 1, positive values, and an even timestep count")
    if args.serial_reference_root and (not args.run or 1 in args.ranks):
        parser.error("--serial-reference-root requires --run and parallel-only rank counts")
    if args.nsys and not args.run: parser.error("--nsys requires --run")
    if args.nsys and args.skip_warmup: parser.error("--nsys requires the separate warmup run")
    slots = int(os.environ.get("SLURM_NTASKS", "1"))
    if args.run and max(args.ranks) > slots:
        parser.error("request enough Slurm tasks with one CPU each for the largest rank count")
    if args.run and int(os.environ.get("SLURM_JOB_NUM_NODES", "1")) != 1:
        parser.error("this benchmark requires a single-node allocation")
    args.output = args.output.resolve()
    args.output.mkdir(parents=True)
    cpu_allocation = binding.allocation() if args.run else None
    if cpu_allocation:
        os.sched_setaffinity(0, set(cpu_allocation["os_cpu_ids"]))
        (args.output/"cpu-allocation.json").write_text(json.dumps(cpu_allocation, indent=2)+"\n")
    env = dict(os.environ, OMP_NUM_THREADS="1")
    metadata = dict(vars(args), output=str(args.output),
                    serial_reference_root=str(args.serial_reference_root.resolve()) if args.serial_reference_root else None,
                    allocation=os.environ.get("CARDIAC_BENCH_ALLOCATION", "unspecified"),
                    source_commit=os.environ.get('CARDIAC_STUDY_SOURCE_COMMIT') or subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=bench.REPO, text=True).strip(),
                    source_dirty=False if os.environ.get('CARDIAC_STUDY_SOURCE_COMMIT') else bool(subprocess.check_output(["git", "status", "--porcelain"], cwd=bench.REPO, text=True).strip()),
                    frozen_source=bool(os.environ.get('CARDIAC_STUDY_SOURCE_COMMIT')),
                    initial_loadavg=os.getloadavg(), gpu_count=1,
                    script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                    slurm_job_id=os.environ.get("SLURM_JOB_ID"), cuda_mps_pipe_directory=os.environ.get("CUDA_MPS_PIPE_DIRECTORY"))
    metadata["cpu_allocation"] = cpu_allocation
    metadata["cpu_binding_script_sha256"] = hashlib.sha256(Path(binding.__file__).read_bytes()).hexdigest()
    if args.run:
        gpu = subprocess.check_output(["nvidia-smi", "--query-gpu=uuid,name,driver_version", "--format=csv,noheader"], text=True).strip().splitlines()
        if len(gpu) != 1: parser.error("this benchmark requires exactly one physical GPU")
        metadata["gpu"] = gpu[0]
        library = Path(env["FOAM_USER_LIBBIN"]) / "libionicModels.so"
        metadata["ionic_library_sha256"] = hashlib.sha256(library.read_bytes()).hexdigest()
        symbols = subprocess.check_output(["nm", "-D", "--defined-only", str(library)], text=True)
        metadata["tworld_fused_euler"] = "launchTWorldFusedEulerKernel" in symbols
        metadata["bueno_fused_euler"] = "launchBuenoFusedEulerKernel" in symbols and args.bueno_euler_fusion == "on"
    if args.backend == "host":
        env["CUDA_VISIBLE_DEVICES"] = "-1"
    reference_metadata = None
    if args.serial_reference_root:
        reference_metadata = json.loads((args.serial_reference_root/"metadata.json").read_text())
        validate_reference(metadata, reference_metadata)
        metadata["serial_reference_metadata_sha256"] = hashlib.sha256(
            (args.serial_reference_root/"metadata.json").read_bytes()).hexdigest()
    (args.output/"metadata.json").write_text(json.dumps(metadata, indent=2)+"\n")
    cells = int(np.prod(bench.MESHES[args.mesh]))
    summary = {}
    for model in args.models:
        reference = None
        if reference_metadata:
            reference = args.serial_reference_root/model/f"ranks-1/run-{reference_metadata['repeats']}"
            bench.verify(reference, reference_metadata.get("backend", "cuda"))
            rank_phases(reference, 1, args.steps)
        summary[model] = {}
        for ranks in args.ranks:
            walls = []
            second_half_times = []
            for repetition in range(1 if args.skip_warmup else 0, args.repeats+1):
                # Trace only the discarded run; keep timed repetitions untraced.
                traced = args.nsys and repetition == 0
                config = argparse.Namespace(dt=args.dt, substeps=args.substeps, integrator="euler",
                                            ionic_model=model, tissue=bench.MODEL_TISSUES[model], time_coupling_scheme="godunov", bueno_euler_fusion=args.bueno_euler_fusion)
                case = bench.case_inputs(args.output/model/f"ranks-{ranks}/run-{repetition}", args.mesh,
                                         args.steps*args.dt, config, profile=True)
                if args.stimulus_upper_bound is not None:
                    upper = args.stimulus_upper_bound
                    bench.set_entry(case/"constant/electroProperties", "stimulusLocationMax",
                                    f"({upper:.17g} {upper:.17g} 1e-3)")
                if reference_metadata:
                    for name in ("constant/electroProperties", "system/blockMeshDict",
                                 "system/fvSchemes", "system/fvSolution"):
                        if (case/name).read_bytes() != (reference/name).read_bytes():
                            raise ValueError(f"serial reference input differs: {name}")
                bench.set_entry(case/"system/controlDict", "writeInterval", args.steps*args.dt/2)
                if ranks > 1:
                    (case/"system/decomposeParDict").write_text(
                        "FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }\n"
                        f"numberOfSubdomains {ranks};\nmethod simple;\nsimpleCoeffs {{ n ({ranks} 1 1); delta 0.001; }}\n")
                if not args.run: continue
                bench.command(["blockMesh"], case, env, "log.blockMesh")
                executable = ["python3", str(Path(binding.__file__).resolve()), "bind",
                              "--allocation", str(args.output/"cpu-allocation.json"),
                              "--records", str(case/"cpu-binding"), "--", "cardiacFoam"]
                if ranks > 1:
                    bench.command(["decomposePar"], case, env, "log.decomposePar")
                    # Use real Slurm MPI slots; one task with many CPUs is
                    # not advertised as multiple ranks by Open MPI.
                    host = os.environ.get("SLURMD_NODENAME", socket.gethostname())
                    # task/none does not constrain affinity. The wrapper pins
                    # each rank to its reserved OS CPU and records the result.
                    executable = ["mpirun", "--host", f"{host}:{ranks}",
                                  "--bind-to", "none", "--map-by", "slot", "-np", str(ranks)] + executable + ["-parallel"]
                if traced:
                    executable = ["nsys", "profile", "--trace=cuda,nvtx", "--sample=none", "--cpuctxsw=none",
                                  "--force-overwrite=false", "--output=trace"] + executable
                wall = bench.command(executable, case, env, "log.cardiacFoam")
                bench.verify(case, args.backend)
                records = [json.loads((case/"cpu-binding"/f"rank-{rank}.json").read_text())
                           for rank in range(ranks)]
                if any(record["rank"] != rank or record["after"] != [cpu_allocation["os_cpu_ids"][rank]]
                       for rank, record in enumerate(records)):
                    raise RuntimeError("MPI rank binding does not match the allocation")
                phases = rank_phases(case, ranks, args.steps)
                time_name = sorted((p.name for p in (case if ranks == 1 else case/"processor0").iterdir()
                                    if p.is_dir() and re.fullmatch(r"[0-9.eE+-]+", p.name)), key=float)[-1]
                parity = {}
                if ranks == 1:
                    reference = case
                else:
                    parity["states"] = compare_states(reference, case, ranks, model, time_name, cells)
                    bench.command(["reconstructPar", "-time", time_name, "-fields", "(Vm ionicCurrent activationTime)"],
                                  case, env, "log.reconstructPar")
                    parity["fields"] = bench.parity(reference, case, cells)
                result = {"wall_seconds": wall, "traced": traced, "phases": phases, "parity": parity,
                          "cpu_binding": records}
                if traced:
                    bench.command(["nsys", "export", "--type=sqlite", "--output=trace.sqlite", "trace.nsys-rep"], case, env, "log.nsys-export")
                    for report in ("cuda_api_sum", "cuda_gpu_kern_sum", "cuda_gpu_mem_time_sum", "cuda_gpu_mem_size_sum"):
                        bench.command(["nsys", "stats", "--report", report, "--format", "csv", "trace.sqlite"], case, env, report+".csv")
                    kernels = csv_rows(case/"cuda_gpu_kern_sum.csv", "Time (%),")
                    count = sum(int(row["Instances"]) for row in kernels)
                    expected = ranks*args.steps*(args.substeps+1 if model == "TNNPcompactBatched" or (model == "TWorldcompactBatched" and metadata.get("tworld_fused_euler", False)) or (model == "BuenoOroviocompactBatched" and metadata.get("bueno_fused_euler", False)) else 2*args.substeps+2)
                    if count != expected: raise RuntimeError(f"incomplete MPI CUDA trace: {count} != {expected}")
                    result["gpu"] = {"kernel_launches": count, "kernel_seconds": sum(int(row["Total Time (ns)"]) for row in kernels)/1e9}
                (case/"result.json").write_text(json.dumps(result, indent=2)+"\n")
                if repetition:
                    walls.append(wall)
                    second_half_times.append(phases["max_rank_second_half_elapsed_seconds"])
            if args.run:
                median = statistics.median(walls)
                summary[model][ranks] = {"wall_seconds": walls, "median_wall_seconds": median,
                                        "system_cell_updates_per_second": cells*args.steps/median,
                                        "second_half_seconds": second_half_times,
                                        "median_second_half_seconds": statistics.median(second_half_times),
                                        "second_half_cell_updates_per_second": cells*(args.steps//2)/statistics.median(second_half_times),
                                        "last_run": result}
                (args.output/"summary.json").write_text(json.dumps(summary, indent=2)+"\n")
                print(model, ranks, "ranks:", median, "seconds", flush=True)


if __name__ == "__main__":
    main()
