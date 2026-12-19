# Batched ionic models on the CPU and on a CUDA device

One 2D slab (50 mm x 50 mm, 150 x 150 cells, TNNP, one planar wave, 10 ms)
run three times from the same files:

| Run | `ionicModel` | `batchedBackend` | The ionic model runs on |
| --- | --- | --- | --- |
| `scalar` | `TNNP` | — | the CPU, one cell at a time, with the ODE solver (`RKF45`) |
| `host` | `TNNPcompactBatched` | `host` | the CPU, all cells in one loop |
| `cuda` | `TNNPcompactBatched` | `cuda` | a CUDA device |

Use it to check that a build and a machine run the batched models correctly,
and to see what each costs there.

## Run

```bash
./Allrun                # scalar, host and cuda
./Allrun host cuda      # only the runs named: scalar, host, cuda, auto
./Allclean
```

Each run is a copy of the case in `runs/<name>`, with its log in
`log.cardiacFoam.<name>`. The script ends with the time
of each run and a comparison of `Vm` at the last time:

```text
run      ionic model runs on    time [s]
scalar   CPU, scalar            282.83
host     CPU, batched           22.73
cuda     CUDA device            1.47

Vm at t = 0.01, scalar against host: agree (within 1 mV)
Vm at t = 0.01, scalar against cuda: agree (within 1 mV)
Vm at t = 0.01, host against cuda: agree (to round-off)
```

These times are from one machine (one CPU core, one RTX 4000 Ada) and are the
whole run, not only the ionic model. They depend on the machine, the model and
the mesh size: on a small mesh the device has no advantage.

The batched and the scalar model integrate differently (Rush–Larsen with
substeps against an adaptive ODE solver), so they agree to a tolerance, here
1 mV. The host and the device run the same equations and agree to round-off
(relative 1e-8).

## Options

In `constant/ionicProperties`:

| Keyword | Values | Meaning |
| --- | --- | --- |
| `ionicModel` | `<Model>` or `<Model>compactBatched` | scalar or batched model |
| `batchedBackend` | `auto` (default), `host`, `cuda` | where a batched model runs |
| `ODESolver { solver …; }` | `rushLarsen`, `rushLarsen2`, `euler` | Rush–Larsen of first or second order, or explicit Euler |
| `ODESolver { substeps …; }` | integer | ionic steps per tissue time step |

`auto` uses a CUDA device when the build has the kernels and a device is
visible, and the CPU otherwise, so the same case runs on any machine. `host`
always uses the CPU. `cuda` stops with an error when there is no CUDA build or
device, so a run meant for the device cannot fall back unnoticed.

## Without a CUDA device

Nothing extra is needed: a normal build has no CUDA code, and `scalar`, `host`
and `auto` run on the CPU. `./Allrun` then skips the `cuda` run with a message.

The CUDA build is `export CARDIAC_ENABLE_CUDA=1` before `./Allwmake`; see
[`docs/gpu-ionic-models.md`](../../../docs/gpu-ionic-models.md). A run on a
device prints `using CUDA device` in its log.

## Regression

None here. The agreement of scalar, host and device runs is checked on a small
slab by [`configurationChecks`](../../configurationChecks/README.md).
