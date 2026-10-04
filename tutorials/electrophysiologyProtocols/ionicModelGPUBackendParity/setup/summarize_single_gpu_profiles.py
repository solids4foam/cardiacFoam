#!/usr/bin/env python3
"""Summarize elapsed phase scopes on the slowest rank in each measured run."""

import argparse
import hashlib
import json
from pathlib import Path

from benchmark_gpu import MESHES, read_phase_profile

SCOPES = {
    "elapsed": "application::main",
    "ionic": "cardiac::ionic.advance",
    "diffusion": "cardiac::diffusion.implicit",
    "matrix_solve": "fvMatrix::solve.Vm",
    "linear_solver": "lduMatrix::solver.Vm",
}


def summarize(case, ranks, steps):
    results = []
    for rank in range(ranks):
        folder = case if ranks == 1 else case / f"processor{rank}"
        paths = sorted(folder.glob("*/uniform/profiling"),
                       key=lambda p: float(p.parent.parent.name))
        if len(paths) != 2:
            raise ValueError(f"expected two profiling snapshots: {folder}")
        first, last = (read_phase_profile(p, prefix="") for p in paths)
        if last[SCOPES["ionic"]]["calls"] - first[SCOPES["ionic"]]["calls"] != steps//2:
            raise ValueError(f"unexpected second-half step count: {folder}")
        seconds = {name: last[scope]["totalTime"] - first[scope]["totalTime"]
                   for name, scope in SCOPES.items()}
        seconds["diffusion_outside_matrix_solve"] = seconds["diffusion"] - seconds["matrix_solve"]
        seconds["matrix_solve_outside_linear_solver"] = seconds["matrix_solve"] - seconds["linear_solver"]
        seconds["outside_ionic_diffusion"] = seconds["elapsed"] - seconds["ionic"] - seconds["diffusion"]
        if min(seconds.values()) < -1e-6:
            raise ValueError(f"inconsistent nested phase scopes: {folder}: {seconds}")
        results.append({"rank": rank, "seconds": seconds,
                        "profiling_sha256": [hashlib.sha256(p.read_bytes()).hexdigest() for p in paths]})
    # Use every phase from the same rank. Independent phase maxima cannot
    # be added into an elapsed-time breakdown.
    critical = max(results, key=lambda r: r["seconds"]["elapsed"])
    return {"critical_rank": critical, "per_rank": results}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("roots", nargs="+", type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error("output must be a new file")
    output = {"definition": "Second-half wall scopes from the rank with the longest elapsed window; includes output and waiting, not pure compute.",
              "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
              "runs": []}
    for root in args.roots:
        metadata = json.loads((root / "metadata.json").read_text())
        groups = json.loads((root / "summary.json").read_text())
        cells = 1
        for count in MESHES[metadata["mesh"]]:
            cells *= count
        for model, measurements in groups.items():
            for n in measurements:
                ranks = int(n)
                for repetition in range(1, metadata["repeats"] + 1):
                    case = root / model / f"ranks-{ranks}/run-{repetition}"
                    record = summarize(case, ranks, metadata["steps"])
                    record.update(root=str(root.resolve()), model=model, ranks=ranks,
                                  repetition=repetition, global_cells=cells,
                                  tissue_updates=metadata["steps"]//2)
                    elapsed = record["critical_rank"]["seconds"]["elapsed"]
                    record["system_cell_updates_per_second"] = cells*(metadata["steps"]//2)/elapsed
                    output["runs"].append(record)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(output, indent=2) + "\n")
    for run in output["runs"]:
        print(Path(run["root"]).name, run["ranks"], run["critical_rank"]["seconds"])


if __name__ == "__main__":
    main()
