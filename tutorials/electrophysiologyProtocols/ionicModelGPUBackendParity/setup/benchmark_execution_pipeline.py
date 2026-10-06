#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare full Godunov/Euler execution configurations for each chosen model.

Run inside the private-MPS wrapper. Outputs are fresh, machine/build-specific
measurements and recommendations; no production settings are changed.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import statistics
import sys

import numpy as np
import benchmark_gpu as bench
import benchmark_single_gpu_mpi as mpi
from benchmark_ionic_execution import recommendation


def prune_generated(campaign):
    """Prune only this fresh campaign after parity/phase evidence is exported."""
    removed = 0
    for path in list(campaign.rglob("constant/polyMesh")):
        removed += sum(p.stat().st_size for p in path.rglob("*") if p.is_file())
        shutil.rmtree(path)
    for path in list(campaign.rglob("*")):
        if not path.is_dir() or not re.fullmatch(r"[0-9.eE+-]+", path.name) or float(path.name) <= 0:
            continue
        for item in list(path.iterdir()):
            if item.name == "uniform":
                continue
            removed += sum(p.stat().st_size for p in item.rglob("*") if p.is_file()) if item.is_dir() else item.stat().st_size
            if item.is_dir():
                shutil.rmtree(item)
            else:
                item.unlink()
    return removed


def serial_parity(reference, candidate, model, steps, dt, cells):
    time_name = f"{steps*dt:.12g}"
    a = mpi.states(reference/time_name/(model+"State"))
    b = mpi.states(candidate/time_name/(model+"State"))
    error = np.abs(a-b)
    atol = np.full(a.shape[1], 1e-12)
    atol[0] = 1e-10/(85.7/1000 if model == "BuenoOroviocompactBatched" else 1/1000)
    if not (error <= atol+1e-10*np.abs(a)).all():
        raise RuntimeError("cross-configuration serial state mismatch")
    return {"max_state_abs": float(error.max()), "reference_sha256": hashlib.sha256((reference/time_name/(model+"State")).read_bytes()).hexdigest(),
            "candidate_sha256": hashlib.sha256((candidate/time_name/(model+"State")).read_bytes()).hexdigest(),
            "fields": bench.parity(reference, candidate, cells)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--models", nargs="+", choices=bench.MODEL_TISSUES,
                        default=["TNNPcompactBatched", "BuenoOroviocompactBatched"])
    parser.add_argument("--meshes", nargs="+", choices=bench.MESHES, default=["small", "large"])
    parser.add_argument("--ranks", nargs="+", type=int, default=[1, 24, 48])
    parser.add_argument("--steps", type=int, default=200)
    parser.add_argument("--dt", type=float, default=2e-6)
    parser.add_argument("--pairs", type=int, default=3)
    parser.add_argument("--minimum-gain", type=float, default=0.03)
    parser.add_argument("--baseline-lib", type=Path, help="optional pre-fusion library for the Bueno GPU control")
    args = parser.parse_args()
    if args.output.exists() or min(args.ranks) != 1 or args.pairs < 3 or args.steps < 2 or args.steps % 2 or args.dt <= 0 or not 0 <= args.minimum_gain < 1:
        parser.error("new output, ranks including 1, >=3 pairs, positive even steps/dt and a gain in [0,1) required")
    args.output.mkdir(parents=True)
    library = Path(os.environ["FOAM_USER_LIBBIN"])
    original_ld = os.environ["LD_LIBRARY_PATH"]
    metadata = {"models": args.models, "meshes": args.meshes, "ranks": args.ranks,
                "steps": args.steps, "dt": args.dt, "substeps": 5, "integrator": "Euler", "coupling": "Godunov",
                "discarded_pair": 0, "retained_pairs": args.pairs, "stimulus_upper_bound": 0.001500001,
                "scope": "Full solver, one physical GPU/private MPS; no model substitution. Batched Euler parity only.",
                "library_sha256": hashlib.sha256((library/"libionicModels.so").read_bytes()).hexdigest()}
    if args.baseline_lib:
        metadata["baseline_library_sha256"] = hashlib.sha256((args.baseline_lib/"libionicModels.so").read_bytes()).hexdigest()
    (args.output/"metadata.json").write_text(json.dumps(metadata, indent=2)+"\n")
    records, parity, decisions = [], [], {}
    for model in args.models:
        decisions[model] = {}
        variants = [("host", library, "host", "off"), ("cuda", library, "cuda", "on")]
        if model == "BuenoOroviocompactBatched":
            variants.append(("cuda-separate", library, "cuda", "off"))
        if args.baseline_lib:
            baseline_name = "cuda-before-fusion" if model == "BuenoOroviocompactBatched" else "cuda-baseline"
            variants.append((baseline_name, args.baseline_lib, "cuda", "off"))
        for mesh in args.meshes:
            samples = {f"{v}/{r}": [] for v, _, _, _ in variants for r in args.ranks}
            ionic = {name: [] for name in samples}
            for pair in range(args.pairs+1):
                completed = {}
                order = variants[pair % len(variants):]+variants[:pair % len(variants)]
                for name, lib, backend, fusion in order:
                    os.environ["FOAM_USER_LIBBIN"] = str(lib)
                    os.environ["LD_LIBRARY_PATH"] = str(lib)+":/usr/lib/cuda/lib64:"+original_ld
                    output = args.output/model/mesh/f"pair-{pair}"/name
                    sys.argv = ["benchmark_single_gpu_mpi.py", "--output", str(output), "--models", model,
                                "--mesh", mesh, "--ranks", *map(str, args.ranks), "--backend", backend,
                                "--steps", str(args.steps), "--dt", str(args.dt), "--repeats", "1",
                                "--skip-warmup", "--bueno-euler-fusion", fusion, "--stimulus-upper-bound", "0.001500001", "--run"]
                    mpi.main()
                    summary = json.loads((output/"summary.json").read_text())[model]
                    for rank in args.ranks:
                        result = summary[str(rank)]
                        key = f"{name}/{rank}"
                        elapsed = result["median_second_half_seconds"]
                        phase = result["last_run"]["phases"]["second_half_aggregate"]["cardiac::ionic.advance"]["max_rank_seconds"]
                        phases = result["last_run"]["phases"]
                        critical = max(phases['ranks'], key=lambda r: r['second_half_elapsed_seconds'])
                        diffusion = phases['second_half_aggregate']['cardiac::diffusion.implicit']['max_rank_seconds']
                        records.append({"model": model, "mesh": mesh, "pair": pair, "variant": name, "ranks": rank,
                                        "second_half_seconds": elapsed, "critical_ionic_seconds": phase,
                                        "max_rank_diffusion_seconds": diffusion,
                                        "median_rank_ionic_seconds": statistics.median(r['second_half']['cardiac::ionic.advance']['totalTime'] for r in phases['ranks']),
                                        "elapsed_critical_rank": critical['rank'],
                                        "elapsed_critical_rank_ionic_seconds": critical['second_half']['cardiac::ionic.advance']['totalTime'],
                                        "elapsed_critical_rank_diffusion_seconds": critical['second_half']['cardiac::diffusion.implicit']['totalTime'],
                                        "wall_seconds": result["median_wall_seconds"], "retained": bool(pair)})
                        if pair:
                            samples[key].append(elapsed)
                            ionic[key].append(phase)
                    completed[name] = output/model/"ranks-1/run-1"
                for name, _, _, _ in variants[1:]:
                    parity.append({"model": model, "mesh": mesh, "pair": pair, "variant": name,
                                   **serial_parity(completed["host"], completed[name], model, args.steps, args.dt, int(np.prod(bench.MESHES[mesh])))})
                # MPI parity for every variant was checked by the inner harness.
                (args.output/"progress.json").write_text(json.dumps({"metadata": metadata, "records": records, "parity": parity}, indent=2)+"\n")
                deleted = prune_generated(args.output/model/mesh/f"pair-{pair}")
                (args.output/model/mesh/f"pair-{pair}/cleanup.json").write_text(json.dumps({"bytes_removed": deleted, "after_parity_export": True})+"\n")
                print("PIPELINE_PAIR_PASS", model, mesh, pair, flush=True)
            decision = recommendation(samples, args.minimum_gain)
            decision["solver_confirmed"] = True
            decision["metric"] = "max-rank second-half solver elapsed time"
            decision["gpu_only"] = recommendation({name: values for name, values in samples.items() if name.startswith("cuda")}, args.minimum_gain)
            decision["gpu_only"]["solver_confirmed"] = True
            decision["critical_ionic_medians"] = {name: statistics.median(values) for name, values in ionic.items()}
            decisions[model][mesh] = decision
            (args.output/"results.json").write_text(json.dumps({"metadata": metadata, "records": records, "parity": parity, "decisions": decisions}, indent=2)+"\n")
    os.environ["FOAM_USER_LIBBIN"] = str(library)
    os.environ["LD_LIBRARY_PATH"] = original_ld
    print(json.dumps(decisions, indent=2))


if __name__ == "__main__":
    main()
