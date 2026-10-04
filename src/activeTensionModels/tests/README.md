# CUDA stretch-rate parity

Both Land models must preserve the supplied stretch rate across repeated
right-hand-side evaluations. The coupled update uploads that input once, but
evaluates the equations several times for substeps and final output. This
test compares three consecutive device evaluations with the host equations
at negative, zero and positive rates. Its tolerance is `1e-11 + 1e-11*abs(host)`.

Run from the repository root with a CUDA compiler and a GPU:

```bash
nvcc -std=c++17 -arch=sm_86 \
    -I src/activeTensionModels/LandNiedererBatched \
    src/activeTensionModels/tests/cudaStretchRateParity.cu \
    -o /tmp/cudaStretchRateParity
/tmp/cudaStretchRateParity

nvcc -std=c++17 -arch=sm_86 -DTWORLD \
    -I src/activeTensionModels/LandNiedererTWorldBatched \
    src/activeTensionModels/tests/cudaStretchRateParity.cu \
    -o /tmp/cudaStretchRateParityTWorld
/tmp/cudaStretchRateParityTWorld
```

Choose the architecture for your toolchain and hardware. On the validation
host CUDA 11.5 requires `-ccbin /usr/bin/g++-10`; launch each executable with
`srun -N1 -n1 -p dev`. This is a kernel input regression, not a replacement
for time-integrated single-cell and coupled-slab validation.

## Prescribed-input Land replay and rollback

`prescribedLandParity/Allrun` builds a utility against the selected
`FOAM_USER_LIBBIN` and runs the actual host/CUDA wrappers for 3,000 matched
updates at one and ten substeps. Every cell gets the same input history on
both backends; alternating stretch perturbations exercise rate clipping.
It compares tension, all states and all rates over the entire history.
The script requires a device-dispatch log line, so host fallback fails it.

At the first two updates it also rejects three trial advances, restores the
checkpoint, and compares the accepted advance with an untouched host model.
The first checkpoint precedes device allocation; the second uses resident
device states. This checks that rejected trials restore ODE state and stretch
history and do not integrate the accepted time step more than once.
The utility also checks scalar Land rollback against an untouched RKF45 model.
Absolute replay limits are `1e-12` kPa for tension and `1e-13` for states
and rates; scalar rollback checks tension and states at the same limits.

Source OpenFOAM, select the matching CUDA libraries and application directory,
then run `bash src/activeTensionModels/tests/prescribedLandParity/Allrun` on
the GPU compute node. The utility writes its executable into
`FOAM_USER_APPBIN`.
