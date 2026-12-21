# cardiacFoam

[![Build and test](https://github.com/solids4foam/cardiacFoam/actions/workflows/buildAndTest.yml/badge.svg)](https://github.com/solids4foam/cardiacFoam/actions/workflows/buildAndTest.yml)
[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](LICENSE)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25056458.svg)](https://doi.org/10.5281/zenodo.25056458)

cardiacFoam is an OpenFOAM toolbox for cardiac electrophysiology, with electromechanics through solids4foam under development. It covers the range from a single cell to the ventricles: action potentials from 12 published cell models, activation across tissue (monodomain, bidomain or eikonal), Purkinje networks, ECGs, and, with solids4foam, active tension and contraction. Every model is chosen by name in the case's dictionaries.

It combines two parts: the electrophysiology libraries in this repository and [solids4foam](https://github.com/solids4foam/solids4foam) for the solid mechanics. Electrophysiology runs on its own; electromechanics is electrophysiology plus solids4foam, and that coupling is still under development.

## Get it

```bash
git clone https://github.com/solids4foam/cardiacFoam.git
cd cardiacFoam
```

You need OpenFOAM **v2312, v2412 or v2512**, sourced in your shell. Electromechanics also needs solids4foam; see [Build modes](#build-modes).

## Build

```bash
./Allwmake
```

## Run a first case

```bash
cd tutorials/electrophysiologyProtocols/singleCell
./Allrun
```

This runs a single TWorld endocardial cell, paced twice at 1000 ms, for 2 s of simulated time. The voltage trace is written to `postProcessing/TWorld_endocardialCells_S1_1000.txt`, and `./Allclean` resets the case. All the other cases are listed in [tutorials](tutorials/README.md).

## Simulate the ventricles

`tutorials/idealizedHeart/electroHeart/monodomain` simulates electrophysiology on an idealized biventricular geometry (123,617 cells), with a Purkinje network and a pseudo-ECG; its siblings `hybrid` and `eikonal` run the same heart with other solvers. Its mesh is stored with Git LFS, and the case reads `../../mesh`, so copy the whole `idealizedHeart` folder and set the run length on your copy:

```bash
git lfs install && git lfs pull
mkdir -p "$FOAM_RUN" && cp -r tutorials/idealizedHeart "$FOAM_RUN"/
cd "$FOAM_RUN"/idealizedHeart/electroHeart/monodomain
foamDictionary system/controlDict -entry endTime -set 0.6
./Allrun parallel
```

The tutorial stops at 0.04 s so that its regression test stays short; the `foamDictionary` line sets a longer run, 0.6 s here. At a `deltaT` of 2e-5 that is 30,000 steps, so `./Allrun parallel` splits it over 6 processors, which takes roughly 10 minutes on a recent laptop. Leave out `parallel` to run in serial.

## Where to go next

- [tutorials/](tutorials/README.md): runnable cases, verification studies and benchmarks.
- [src/](src/README.md): the libraries and what each one is for.
- [applications/utilities/](applications/utilities/README.md): tools for preparing and post-processing cases.
- [src/verificationModels/](src/verificationModels/README.md) and [tutorials/manufacturedSolutions/](tutorials/manufacturedSolutions/README.md): how the numerics are verified.
- [docs/manufactured-solutions.md](docs/manufactured-solutions.md): the manufactured solutions, their construction documents, and the exact solutions as NumPy modules for use in other codes.
- [docs/gpu-ionic-models.md](docs/gpu-ionic-models.md): the batched ionic and active tension models on an NVIDIA GPU: build, keywords, limits, checks and a reference measurement.

## Build modes

`./Allwmake` chooses the mode through `etc/resolveSolids4Foam.sh`:

- **Full.** Used when `SOLIDS4FOAM_INST_DIR` points at a built solids4foam or, if that variable is unset, when a built copy is found in `modules/solids4foam`, `~/solids4foam` or `$WM_PROJECT_USER_DIR/solids4foam`. Everything builds, including electromechanics.
- **Lightweight.** Used when no built solids4foam is found, or when you set `FORCE_LIGHTWEIGHT_PHYSICSMODEL=1`. Everything except electromechanics builds.

To use the bundled solids4foam:

```bash
git submodule update --init --recursive
(cd modules/solids4foam && ./Allwmake)
```

The coupling to solids4foam is still under development. The electromechanics cases use two solids4foam features that are not yet in a [solids4foam](https://github.com/solids4foam/solids4foam) release, a body force in the total-Lagrangian solid and an optional active tension in the electromechanical law, so they run only against the revision pinned in `modules/solids4foam`. Against a released solids4foam the full build compiles, and the electromechanics cases are not expected to run.

## Testing

```bash
CARDIAC_REGRESSION_BUILD_MODE=lightweight ./tutorials/Alltest-regression
```

For a full build, use `CARDIAC_REGRESSION_BUILD_MODE=with-solids4foam`. The mode must match how you built.

`./tutorials/Alltest-regression --list` prints the discovered cases and
`--only PATTERN` runs a subset, e.g. `--only bidomain --only purkinje`. Every
case's `regression/regressionTest.sh` is a short declaration on top of
`tutorials/regression/lib.sh`, which runs the case, fails when a solver log
is incomplete or reports a fatal error, and compares the outputs against the
case's `regression/*.reference`.

## Contributing

Bug reports, questions and pull requests are welcome; see [CONTRIBUTING.md](CONTRIBUTING.md).

## Licence and citation

cardiacFoam is active research software, released under the [GNU GPL v3](LICENSE). If you use it in published work, please cite the archived release you used: each GitHub release is archived on [Zenodo](https://zenodo.org/communities/xenosim) with its own DOI, and the citation metadata is in [CITATION.cff](CITATION.cff) (GitHub's "Cite this repository" button). The DOI [10.5281/zenodo.25056458](https://doi.org/10.5281/zenodo.25056458) covers all releases and resolves to the latest one.

## Funding

![Funded by the European Union and the European Research Council](fundingLogoERC-EU.png)

Funded by the European Union. Views and opinions expressed are however those of the author(s) only and do not necessarily reflect those of the European Union or the European Research Council Executive Agency. Neither the European Union nor the granting authority can be held responsible for them.

This work is supported by ERC grant XenoSim, 101088740 ([CORDIS](https://cordis.europa.eu/project/id/101088740)).
