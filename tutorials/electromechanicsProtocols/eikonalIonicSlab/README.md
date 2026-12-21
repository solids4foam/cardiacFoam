# eikonalIonicSlab tutorial

## What it does

The Niederer et al. (2011) slab in electromechanics, on the spring end
supports of [springSupportedSlab](../springSupportedSlab/README.md), with
the electrophysiology of `myocardiumModel eikonalIonic`. The eikonal solves
the activation times once. Every cell then integrates its own TNNP model,
with its own voltage, from t = 0, fires the first pulse of its
`singleCellStimulus` at its activation time, and advances its
`LandNiedererTWorld` tension in the same cell system. No tissue equation
is solved after the first step. Two `ionicModels` blocks give the lower half
of the slab (z < 3.5 mm) endocardial cells and the upper half epicardial
cells. The case writes `Ta` at pairs of probes, one in each cell type, and the
displacement of each end.

- **Exercises:** `myocardiumModel eikonalIonic`: the activation passed to
  ionic cells that carry their own voltage, two ionic populations with one
  tension model, single-cell pre-pacing of each population without a `Vm`
  field, and the ionic output variables of the cells.
- **Use it for:** a first look at eikonal-driven cell models in
  electromechanics, where the stretch reaches every cell, activated or not,
  at every step.

## Regression

Tier: `full`. Markers: `needs-solids4foam` (exits 77 in `lightweight` build
mode).

`regression/regressionTest.sh` runs `./Allrun` once, serial, with the default
`system/caseParameters` (`kEnds = 1e7`, `deltaT = 1e-4`) but `endTime = 0.1`
instead of the tutorial's 0.25. It compares
`regression/eikonalIonicSlab.reference` (values frozen from an earlier run of
the code):

- `Ta` at 0.05 s at x = 0.75, 10.25 and 19.25 mm in both cell types, and at
  0.1 s near the stimulus and at the far end (tolerance 50 Pa; the two cell
  types differ by 100–175 Pa)
- `Dx` on `xMin` at 0.05 and 0.1 s and on `xMax` at 0.1 s, the shortening
  against the end springs (tolerance 7e-6 m)

The activation is a plane wave that reaches the far end at 28.6 ms.

```bash
./regression/regressionTest.sh
```

## Folder structure

```text
tutorials/electromechanicsProtocols/eikonalIonicSlab/
├── 0/
│   ├── electro/activationTime  -1 (not activated); the stimulus box seeds 0
│   └── solid/
│       ├── D                   solidSpringDashpot ends (xMin, xMax), free lateral faces
│       ├── f0                  fibres along x
├── constant/
│   ├── physicsProperties       electroMechanicalModel
│   ├── electroMechanicalProperties   the two regions
│   ├── activeTensionProperties       the active-tension model
│   ├── electro/                electroProperties, myocardiumProperties,
│   │                           ionicProperties, prePacingProperties
│   └── solid/                  solidProperties, mechanicalProperties, ...
├── system/
│   ├── caseParameters          kEnds, deltaT, endTime
│   ├── controlDict             Ta probes, end displacement outputs
│   ├── blockMeshDict           patches xMin, xMax, lateral
│   ├── Taprobes
│   ├── electro/, solid/        region fvSchemes, fvSolution, decomposeParDict
│   └── electro/setExprFieldsDict    t = z/7 mm, which assigns the blocks
├── regression/
│   ├── regressionTest.sh
│   ├── eikonalIonicSlab.reference
│   └── tier, needs-solids4foam
├── Allrun
└── Allclean
```

## Case setup

- **Geometry:** 20 × 3 × 7 mm slab, 40 × 6 × 14 hexahedra (0.5 mm), fibres
  along x.
- **Activation:** `myocardiumModel eikonalIonic` with the monodomain
  conductivities of the Niederer slab and `c0 = 66`. The seed box covers the
  whole x = 0 layer, so activation travels along the fibres as a plane wave.
  It is solved once, in the first step.
- **Cells** (`constant/electro/ionicProperties`): two `ionicModels` blocks,
  selected by the field `t = z/7 mm` that `Allrun` writes with
  `setExprFields`:
  - `endocardium`: TNNP endocardial cells, `t` in (0, 0.5)
  - `epicardium`: TNNP epicardial cells, `t` in (0.5, 1)

  Each cell fires the first pulse of `singleCellStimulus` (1 ms, amplitude
  60) at its activation time. The cells export `V` and `Ca_i`, written with
  the electro fields.
- **Pre-pacing** (`constant/electro/prePacingProperties`): one TNNP cell with
  its tension per block is paced at 1 Hz to a limit cycle, and seeds the
  states of its block.
- **Coupling:** `sequentialElectroMechanical` with `LandNiedererTWorld`
  active tension, `activeTensionSignal electro` (the default).
- **Mechanics:** as in `springSupportedSlab`: total Lagrangian, dynamic,
  neo-Hookean passive law (E = 100 kPa, ν = 0.3), `solidSpringDashpot` ends
  with `kNormal = kTangential = $kEnds`, traction-free lateral faces.
- **Time step:** `deltaT = 1e-4` s. With no tissue equation the time step is
  set by the mechanics and the tension; each cell's ODE solver keeps its own
  adaptive step, and a cell's step is split where its pulse starts and ends.

## Running

```bash
./Allrun            # serial
./Allrun parallel   # 6 subdomains per region (system/*/decomposeParDict)
./Allclean
```
