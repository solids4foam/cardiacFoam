# Electrophysiology protocols

Standard electrophysiology protocols and sanity checks — restitution,
conduction velocity, transmural heterogeneity, and re-entry behaviour — on
small, fast, meshless-or-1D/2D cases.

```text
electrophysiologyProtocols/
├── singleCell/                 single-point AP runs and ionic-model sweeps
├── ionicHeterogeneity/         transmural heterogeneity probe (meshless)
├── restitutionCurves_s1s2Protocol/  S1-S2 APD restitution curves
├── cableProtocol/               1D conduction-velocity calibration
│   ├── monodomain1DCableCV/
│   └── eikonal1DCableCV/
├── rotorInstability/            sustained re-entry / spiral-wave check
├── batchedBackends/             scalar, batched CPU and CUDA runs of one slab
└── purkinjeRestitution2D/       multi-beat Purkinje network coupled to a 2D slab
    ├── antegrade/               restitution network paced at its root
    ├── retrograde/              restitution network entered from the tissue
    └── monodomain/              cable network, reaction-diffusion coupling
```

## `singleCell/`

Single integration-point electrophysiology: runs an ionic model with no
spatial PDE. The baseline sanity check for any ionic-model change.

## `ionicHeterogeneity/`

Runs the meshless `ionicHeterogeneityProbe` utility to check that the
`ionicHeterogeneity` transmural blend itself (endo/M-cell/epi bands, with
smoothed transitions) is stable — the action potential varies smoothly
across the transmural coordinate, with no shape breakdown at a band
boundary. It checks the blending mechanism itself; for a
specific ionic model's physiology or a disease state, see "Pre-checking
tissue types and pathologies" below.

## `restitutionCurves_s1s2Protocol/`

Single-cell S1-S2 pacing sweeps that generate APD/conduction restitution
curves, which show alternans risk and rate-dependent behaviour.

## `cableProtocol/`

Minimal 1D tissue-scale conduction-velocity calibration, once per myocardium
solver (`monodomain1DCableCV`, `eikonal1DCableCV`), used to tune conductivity
against a target CV.

## `rotorInstability/`

A 2D slab workflow that initiates and sustains re-entrant spiral waves
(rotors) with multiple stimuli — checks that the solver and numerical
scheme can sustain self-perpetuating re-entry without spuriously damping or
blowing up.

## `batchedBackends/`

One 2D slab run three times: with the scalar ionic model, with the batched
model on the CPU and with the batched model on a CUDA device. It shows the
`batchedBackend`, `batchedIntegrator` and `batchedSubsteps` keywords, checks
that the three runs agree, and reports the time of each on the machine at
hand. Without a CUDA build or device the device run is skipped.

## `purkinjeRestitution2D/`

A small Purkinje tree coupled to a 2D monodomain slab, paced over several
beats, in three sibling cases. `antegrade` checks the network's escape
rhythm, capture and block at short coupling intervals; `retrograde`
activation from the tissue; `monodomain` the reaction-diffusion network
coupling in parallel.

## Pre-checking tissue types and pathologies

`singleCell` and `ionicHeterogeneity` also check the action-potential
shape and duration of a tissue type or an ionic parametrisation (e.g. an
`ionicConstantOverrides` block) at single-cell or meshless scale.

## Regression

| Case | Tier |
| --- | --- |
| `singleCell` | `regression` |
| `ionicHeterogeneity` | `regression` (including the `ionicConstantOverrides` run) |
| `rotorInstability` | `full` |
| `purkinjeRestitution2D/antegrade`, `purkinjeRestitution2D/retrograde`, `purkinjeRestitution2D/monodomain` | `full` |
| `restitutionCurves_s1s2Protocol` | `regression` (the S2 stimulus and the Euler integrator) |
| `cableProtocol/monodomain1DCableCV` | `none`: the monodomain is checked by `manufacturedSolutions/monodomain/cube` and the Niederer benchmark |
| `cableProtocol/eikonal1DCableCV` | `none`: the eikonal solver is checked by `manufacturedSolutions/eikonal/cube` |

Each case README says what its regression checks; `../README.md` gives the
tiers and the rule for when a case has a regression.
