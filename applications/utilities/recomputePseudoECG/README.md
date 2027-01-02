# recomputePseudoECG

Recomputes the pseudo-ECG signals from stored `Vm` and conductivity fields
without re-running the full 3-D simulation. Useful when electrode positions
need to be corrected or a new electrode configuration needs to be evaluated.

## What it does

1. Reads the electro dictionaries of the case (`constant/electroProperties`
   and the files it declares) and extracts the electrode positions from the
   first entry of `constant/ecgProperties` that has `electrodePositions`
   (else the first entry, with the shared `electrodePositions`).
2. Reads the conductivity tensor once: the field `Conductivity`
   (`ConductivityIntracellular` for a bidomain myocardium) with
   `conductivitySource field`, or the value in
   `constant/myocardiumProperties` with `conductivitySource uniform`.
3. Iterates over every stored time directory (or a selected range).
4. For each time step:
   - Reads the `Vm` field.
   - Computes `fvc::grad(Vm)` via the Green-Gauss scheme.
   - Applies the Gima-Rudy dipole integral over all mesh cells:

         phi(P) = 1/(4 pi sigmaExtracellular)
                  sum_c  (sigma_c . grad(Vm)_c) . (x_c - P) * V_c
                         / |x_c - P|^3

     `sigmaExtracellular` is required in the ECG domain entry, as for the
     `pseudoECG` model.

5. Writes `postProcessing/pseudoECG.dat` (header + one row per stored time
   that holds `Vm`).

The output file has the header and columns of the `pseudoECG.dat` written
during a normal `cardiacFoam` run, with numbers in the default stream
precision, and is compatible with `plot_pseudo_ecg.py`.

## Usage

    # Recompute all stored time steps
    recomputePseudoECG

    # Selected time range
    recomputePseudoECG -time '0.1:0.5'

    # Write to a separate file (keep the original)
    recomputePseudoECG -output postProcessing/pseudoECG_corrected.dat

    # Parallel
    mpirun -np 6 recomputePseudoECG -parallel

## Options

| Option | Default | Description |
|---|---|---|
| `-output <path>` | `postProcessing/pseudoECG.dat` of the case | Output file path, relative to the working directory |
| `-vmField <name>` | `Vm` | Name of the membrane potential field to read |
| `-sigmaField <name>` | solver canonical name | Override `Conductivity` (mono/eikonal) or `ConductivityIntracellular` (bidomain) |
| `-time <range>` | all | OpenFOAM time selector, e.g. `'0.1:0.5'` or `'latest'` |

## Notes

- Conductivity uses the same `conductivitySource` contract as `cardiacFoam`.
  `field` mode searches the canonical static field and fails if it is absent;
  `uniform` mode uses the value in `myocardiumProperties` and does not probe
  disk.
- Electrode positions are taken from the first entry of
  `constant/ecgProperties` that has them. Update the positions there and
  re-run this utility to correct any errors without re-running the
  simulation.
- Runs in parallel; results are reduced across processors at each time step.
- Approximately 50× faster than a full simulation re-run since no ODE solving
  or Purkinje coupling is performed.
