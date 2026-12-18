"""Run short slabs and replay the second half from the first write."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import shutil
import subprocess
import sys

import numpy as np

from check_local_cells import read


def replace(path, old, new):
    text = path.read_text()
    if text.count(old) != 1:
        raise ValueError(f"Expected one occurrence of {old!r} in {path}")
    path.write_text(text.replace(old, new))


def run(case):
    control = case / "system/controlDict"
    replace(case / "system/caseParameters", "0.25;", "0.02;")
    replace(control, "writePrecision  12;", "writePrecision  17;")
    replace(case / "constant/solid/solidProperties",
            "predictor       false;", "predictor       false;\n    restart         yes;")
    with (case / "run.log").open("w") as log:
        subprocess.run(["./Allrun"], cwd=case, stdout=log, stderr=subprocess.STDOUT,
                       check=True)
    (case / "0.02").rename(case / "reference")
    replace(control, "startFrom       startTime;", "startFrom       latestTime;")
    if case.parent.name != "scalar":
        # The 420 points have a partial tail at both widths.
        replace(case / "constant/electroMechanicalProperties",
                "batchSize 8;", "batchSize 11;")
    with (case / "log.resumed").open("w") as log:
        subprocess.run(["cardiacFoam"], cwd=case, stdout=log, stderr=subprocess.STDOUT,
                       check=True)

    def traces(start):
        def samples(pattern, count=40):
            values = read(case, pattern.format(start), end=0.02)
            expected = np.arange(1, count+1) * (0.01/count) + 0.01
            np.testing.assert_allclose(values[-count:, 0], expected, rtol=0, atol=1e-12)
            return values[-count:, 1:]

        lo, hi = [samples("solid/D_x" + side + "/{}/surfaceFieldValue.dat", 10)
                  for side in ("Min", "Max")]
        return {
            "activation": samples("Vmprobes/electro/{}/activationTime"),
            "Cai": samples("Vmprobes/electro/{}/localCai"),
            "Ta": samples("Taprobes/solid/{}/Ta"),
            "F": samples("Taprobes/solid/{}/F"),
            "shortening": (lo[:, 0] - hi[:, 0]) * 100 / 0.020,
        }

    original, resumed = traces("0"), traces("0.01")
    for name, tol in dict(activation=1e-10, Cai=5e-9, Ta=0.1, F=1e-6,
                          shortening=1e-4).items():
        diff = np.abs(original[name] - resumed[name]).max()
        print(case.parent.name, case.name, name, diff)
        np.testing.assert_allclose(diff, 0, atol=tol)
    return resumed


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("destination", type=Path)
    parser.add_argument("--fixed", action="store_true",
                        help="Also replay coupled Euler and Rush-Larsen slabs")
    args = parser.parse_args()
    root = args.destination.resolve()
    root.mkdir(parents=True)
    setup = Path(__file__).resolve().parents[1] / "setup/local_cells.py"
    subprocess.run([sys.executable, setup, root], check=True)
    cases = [root / backend / mode for backend in ("scalar", "batched")
             for mode in ("off", "on")]
    if args.fixed:
        for method in ("euler", "rushLarsen"):
            case = root / method / "on"
            shutil.copytree(root / "batched" / "on", case)
            replace(case / "constant/electro/ionicProperties",
                    "ODESolver { solver RKF45; absTol 1e-8; relTol 1e-6; }",
                    f"ODESolver {{ solver {method}; substeps 20; }}")
            path = case / "constant/activeTensionProperties"
            head, body = path.read_text().split("ODESolver", 1)
            path.write_text(head + "ODESolver { solver euler; }" + body.split("}", 1)[1])
            cases.append(case)
    with ThreadPoolExecutor(max_workers=4) as pool:
        results = list(pool.map(run, cases))
    for scalar, batched in zip(results[:2], results[2:4]):
        for key in scalar:
            np.testing.assert_array_equal(scalar[key], batched[key])
