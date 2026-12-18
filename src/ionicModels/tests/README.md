# Ionic model tests

Programs that compare the three forms of an ionic model: scalar, batched on
the host, and batched on CUDA. They are not part of `Allwmake`. Build each
one with `wmake` against a `libionicModels` built with `CARDIAC_ENABLE_CUDA`,
and run it where a device is visible:

```bash
wmake src/ionicModels/tests/IonicLifecycle
src/ionicModels/tests/IonicLifecycle/Allrun
wmake src/ionicModels/tests/AllModelVoltageReuse && testAllModelVoltageReuse
```

`IonicNumerics` needs neither OpenFOAM libraries nor a device, and
`BackendSelection` also builds against a CPU-only library. Every program
exits non-zero on a failure and prints a final `..._PASS` or `failures=0`
line.

| Program | Checks |
| --- | --- |
| `testIonicLifecycle` | All twelve models and the batched manufactured model through the run-time API: Euler and Rush-Larsen, prescribed and integrated voltage, 0, 1 and 257 cells, tissue and sex presets, voltage predictor, `setStates`, restart write and read, partial field import. Runs in `IonicLifecycle/case` (`Allrun` makes the mesh); 324 cases |
| `testIonicBackendSelection host\|auto\|cuda` | `batchedBackend`: `cuda` fails without a build or device, `auto` falls back to the host |
| `testIonicProtocol <Model> <integrator> <dt>` | Host against CUDA states and current over two stimuli |
| `testHeterogeneousConstants` | Per-cell constants of Bueno-Orovio, TNNP, ToRORd and TWorld on the device; run in the `IonicLifecycle` case |
| `testTNNPEulerFusion` (`tests/Make`), `testBuenoEulerFusion` | Fused Euler kernel against the separate rate and update kernels; the first also checks the uniform-constant cache |
| `testTWorldEulerRhs`, `testGaurEulerRhs` | Scalar, host and CUDA rates and current, including the fixed integer powers and TWorld's fused Rush-Larsen |
| `testAllModelVoltageReuse`, `testTnnpFixedVoltageReuse`, `testToRORdFixedVoltageReuse`, `testTrovatoFixedVoltageReuse` | Reused voltage-only gate coefficients against a full evaluation in every substep |
| `testIonicNumerics` | `xOverExpm1` and the GHK driving force against a long-double reference |
| `testIonicGhkBoundary`, `testEstablishedGhkLimits`, `testGrandiBoundary`, `testPerisYagueBoundary`, `testRemainingGateLimits`, `testRemainingIonicBoundaries` | Removable 0/0 limits of the rate and GHK expressions, at and next to the singular voltage, in scalar, host and CUDA evaluation, against long-double references |
| `testIonicStimulusOrdering` | The intrinsic stimulus enters the potassium derivative of the step it belongs to |
