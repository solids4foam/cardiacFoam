#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Export a descriptive cross-model scaling study from one resident campaign.

Four models do not identify a universal state-count performance law. Equation
cost, compact support, register pressure and kernel organization also differ.
Use common CPU/separate modes for fits; report fused measurements separately.
"""
import argparse
import csv
import json
from pathlib import Path
import statistics

import numpy as np


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    data = json.loads(args.results.read_text())
    groups = {}
    for run in data["runs"]:
        key = (run["model"], run["cells"], run["mode"])
        values = [float(row["host_seconds"])/int(row["updates"]) for row in run["measurements"]]
        states = {int(row["states"]) for row in run["measurements"]}
        if len(states) != 1 or not all(np.isfinite(v) and v > 0 for v in values):
            raise ValueError("invalid resident measurements")
        group = groups.setdefault(key, {"states": states.pop(), "pairs": [], "events": []})
        group["pairs"].append(statistics.median(values))
        if run["mode"] != "cpu":
            group["events"].append(statistics.median(float(row["event_seconds"])/int(row["updates"]) for row in run["measurements"]))
    rows = []
    for (model, cells, mode), group in sorted(groups.items()):
        if len(group["pairs"]) < 3:
            raise ValueError("at least three paired measurements required")
        rows.append({"model": model, "states": group["states"], "cells": cells,
                     "mode": mode, "milliseconds_per_update": 1000*statistics.median(group["pairs"]),
                     "cuda_event_ms_per_update": 1000*statistics.median(group["events"]) if group["events"] else None,
                     "pair_min_ms": 1000*min(group["pairs"]), "pair_max_ms": 1000*max(group["pairs"])})
    args.output.mkdir(exist_ok=False, parents=True)
    with (args.output/"timings.csv").open("w") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    fits = []
    for cells in sorted({row["cells"] for row in rows}):
        for mode in ("cpu", "separate"):
            subset = sorted([r for r in rows if r["cells"] == cells and r["mode"] == mode], key=lambda r:r["states"])
            if len(subset) < 3:
                continue
            x = np.array([r["states"] for r in subset], dtype=float)
            y = np.array([r["milliseconds_per_update"] for r in subset])
            slope, intercept = np.polyfit(x, y, 1)
            prediction = slope*x+intercept
            sst = np.sum((y-y.mean())**2)
            fits.append({"cells": cells, "mode": mode, "models": [r["model"] for r in subset],
                         "n": len(subset), "slope_ms_per_state": float(slope), "intercept_ms": float(intercept),
                         "r_squared": float(1-np.sum((y-prediction)**2)/sst) if sst else None,
                         "residuals_ms": dict(zip([r["model"] for r in subset], (y-prediction).tolist()))})
    (args.output/"regression.json").write_text(json.dumps({"source": str(args.results.resolve()), "metadata": data["metadata"],
        "scope": "Descriptive linear fits on one machine and quiet prescribed voltage; four models, not a predictive or causal law. CPU/separate modes only. Model equations and implementations differ. CUDA events include submission gaps within the event interval, not kernel-only time. No MPI or physiological accuracy conclusion.",
        "fits": fits}, indent=2)+"\n")
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    sizes = sorted({row["cells"] for row in rows})
    fig, axes = plt.subplots(1, len(sizes), figsize=(3.5*len(sizes), 4.5), squeeze=False)
    for ax, cells in zip(axes[0], sizes):
        for mode, marker in (("cpu", "o"), ("separate", "s"), ("fused", "^")):
            subset = sorted([r for r in rows if r["cells"] == cells and r["mode"] == mode], key=lambda r:r["states"])
            x = [r["states"] for r in subset]
            y = [r["milliseconds_per_update"] for r in subset]
            if subset:
                ax.errorbar(x, y, yerr=[[v-r["pair_min_ms"] for v,r in zip(y,subset)],
                                      [r["pair_max_ms"]-v for v,r in zip(y,subset)]], fmt=marker, label={"cpu": "CPU (1 core)", "separate": "CUDA separate", "fused": "CUDA fused"}[mode], capsize=3)
        ax.set_title(f"{cells:,} cells/client")
        ax.set_xlabel("Model state count")
        ax.set_yscale("log")
        ax.set_xticks([4, 17, 29, 93])
        ax.grid(alpha=.25)
    axes[0,0].set_ylabel("Host execution milliseconds/update")
    axes[0,-1].legend()
    fig.suptitle("Resident Euler: float64, five substeps, one GPU; retained-pair ranges\nStates: 4 Bueno–Orovio, 17 TNNP, 29 Gaur, 93 TWorld")
    fig.tight_layout()
    fig.savefig(args.output/"ionic-scaling.svg")
    fig.savefig(args.output/"ionic-scaling.png", dpi=160)
    plt.close(fig)
    print(json.dumps(fits, indent=2))


if __name__ == "__main__":
    main()
