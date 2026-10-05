#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Calibrate resident Euler execution for a specified model and machine.

This produces provisional configuration recommendations, not a physiological
model choice or a solver/MPI recommendation. Run inside a Slurm allocation.
"""
import argparse
import csv
import hashlib
import io
import json
import os
from pathlib import Path
import statistics
import subprocess

import numpy as np
import slurm_cpu_binding as binding

EXECUTABLES = {"TNNP": "testTNNPEulerPerformance", "BuenoOrovio": "testBuenoEulerPerformance",
               "TWorld": "testTWorldEulerCalibration", "Gaur": "testGaurEulerPerformance"}
MODES = ("cpu", "separate", "fused")


def recommendation(samples, minimum_gain):
    """Require agreement across paired runs and a meaningful median margin."""
    medians = {mode: statistics.median(values) for mode, values in samples.items()}
    ordered = sorted(medians, key=medians.get)
    if len(ordered) < 2:
        return {"fastest_measured": ordered[0], "provisional_choice": None,
                "median_seconds": medians, "solver_confirmed": False,
                "reason": "only one configuration measured"}
    winner, runner_up = ordered[:2]
    gain = 1 - medians[winner]/medians[runner_up]
    consistent = all(x < y for mode in ordered[1:]
                     for x, y in zip(samples[winner], samples[mode]))
    return {"fastest_measured": winner, "provisional_choice": winner if gain >= minimum_gain and consistent else None,
            "median_seconds": medians, "gain_over_runner_up": gain,
            "all_pairs_faster_than_alternatives": consistent, "solver_confirmed": False}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--bin-dir", type=Path, required=True)
    parser.add_argument("--models", nargs="+", choices=EXECUTABLES, default=list(EXECUTABLES))
    parser.add_argument("--cells", nargs="+", type=int, default=[32, 1094, 2188, 52500, 210000])
    parser.add_argument("--updates", type=int, default=100)
    parser.add_argument("--large-batch-updates", type=int, default=20,
                        help="updates for batches >= 50,000 cells; retain sufficient repetitions while limiting CPU reference cost")
    parser.add_argument("--pairs", type=int, default=3)
    parser.add_argument("--minimum-gain", type=float, default=0.03)
    args = parser.parse_args()
    if min(args.cells) < 1 or args.updates < 1 or args.large_batch_updates < 1 or args.pairs < 3 or not 0 <= args.minimum_gain < 1:
        parser.error("positive sizes/updates, at least three pairs and a gain in [0,1) required")
    if args.output.exists():
        parser.error("output must be a new directory")
    allocation = binding.allocation()
    os.sched_setaffinity(0, {allocation["os_cpu_ids"][0]})
    args.output.mkdir(parents=True)
    library = Path(os.environ["FOAM_USER_LIBBIN"])/"libionicModels.so"
    metadata = {"gpu": subprocess.check_output(["nvidia-smi", "--query-gpu=uuid,name,driver_version", "--format=csv,noheader"], text=True).strip(),
                "cpu_model": next(line.split(":", 1)[1].strip() for line in Path("/proc/cpuinfo").read_text().splitlines() if line.startswith("model name")),
                "library_sha256": hashlib.sha256(library.read_bytes()).hexdigest(),
                "executable_sha256": {m: hashlib.sha256((args.bin_dir/EXECUTABLES[m]).read_bytes()).hexdigest() for m in args.models},
                "allocation": allocation, "actual_affinity": sorted(os.sched_getaffinity(0)),
                "updates_by_cells": {n: args.large_batch_updates if n >= 50000 else args.updates for n in args.cells}, "substeps": 5, "model_dt_ms": 0.0004,
                "precision": "float64", "scheme": "Euler, prescribed fixed voltage",
                "scope": "Resident single-client execution; excludes transfer/PDE/MPI and setup. CPU uses one reserved core. No automatic model substitution.",
                "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
    (args.output/"metadata.json").write_text(json.dumps(metadata, indent=2)+"\n")
    runs, parity, choices = [], [], {}
    for model in args.models:
        choices[model] = {}
        for cells in sorted(set(args.cells)):
            updates = args.large_batch_updates if cells >= 50000 else args.updates
            modes = ("cpu", "separate") if model == "Gaur" else MODES
            samples = {mode: [] for mode in modes}
            for pair in range(args.pairs):
                outputs = {}
                # Rotate the starting mode; every process also has one discarded warmup.
                order = modes[pair % len(modes):]+modes[:pair % len(modes)]
                for mode in order:
                    name = f"{model}-{cells}-{pair}-{mode}"
                    raw = args.output/(name+".bin")
                    command = [str(args.bin_dir/EXECUTABLES[model]), str(cells), str(updates), "3", "1", str(raw), mode]
                    result = subprocess.run(command, capture_output=True, text=True, check=True)
                    (args.output/(name+".csv")).write_text(result.stdout)
                    rows = list(csv.DictReader(io.StringIO(result.stdout)))
                    if len(rows) != 3 or any(row["mode"] != mode or row["model"] != model or int(row["cells"]) != cells for row in rows):
                        raise RuntimeError("invalid benchmark output")
                    seconds = statistics.median(float(row["host_seconds"]) for row in rows)
                    samples[mode].append(seconds)
                    runs.append({"model": model, "cells": cells, "pair": pair, "mode": mode, "measurements": rows})
                    outputs[mode] = (np.fromfile(raw, dtype="<f8"), hashlib.sha256(raw.read_bytes()).hexdigest())
                    raw.unlink()
                reference = outputs["cpu"][0]
                for mode in modes[1:]:
                    candidate = outputs[mode][0]
                    error = np.abs(reference-candidate)
                    if not np.isfinite(reference).all() or not np.isfinite(candidate).all() or not (error <= 1e-12+1e-10*np.abs(reference)).all():
                        raise RuntimeError(f"CPU/GPU state/rate/support/current mismatch: {model}/{cells}/{mode}")
                    parity.append({"model": model, "cells": cells, "pair": pair, "mode": mode,
                                   "max_abs": float(error.max()), "reference_sha256": outputs["cpu"][1], "candidate_sha256": outputs[mode][1]})
                print("PAIR_PASS", model, cells, pair, flush=True)
            choices[model][cells] = recommendation(samples, args.minimum_gain)
            (args.output/"results.json").write_text(json.dumps({"metadata": metadata, "runs": runs, "parity": parity, "choices": choices}, indent=2)+"\n")
    print(json.dumps(choices, indent=2))


if __name__ == "__main__":
    main()
