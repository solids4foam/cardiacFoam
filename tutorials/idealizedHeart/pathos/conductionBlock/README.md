# Bundle branch block on the idealized biventricular heart

## What it does

Monodomain tissue simulation modelling left or right bundle branch block via
a modified Purkinje graph with one bundle severed: `Allrun` zeroes the
conductance of one bundle-branch edge (`severBundleBranch`), so that
ventricle's tree is cut off from the root. No `ionicConstantOverrides` are
used — the conduction delay is entirely structural. Two variants of the same
case (`lbbb`, `rbbb`), selected at run time; no default — see Execution below.

- **Exercises:** a Purkinje graph with a zero-conductance edge in the cable
  solver (`monodomain1DSolver`), coupled to monodomain tissue: the blocked
  subtree must stay silent. It is the only regression that checks a severed
  branch in the cable Purkinje solver.
- **Use it for:** bundle branch block activation sequences and pseudo-ECGs on
  both ventricles, and as a starting point for other structural conduction
  defects made by editing the Purkinje graph.

## Regression

Tier: `full`.

`regression/regressionTest.sh` runs `./Allrun lbbb parallel` and
`./Allrun rbbb parallel` (6 subdomains, `scotch`) with `endTime` set to 0.035
instead of the tutorial's 0.7. It compares the two `activationTime` probes of
`system/injectionProbe` at 35 ms against `regression/lbbb.reference` and
`regression/rbbb.reference` (2 rows each, tolerance 1e-4 s, values frozen
from an earlier run of the code): the blocked ventricle's probe still reads
-1 while the other has activated (RV at 31.8 ms in `lbbb`, LV at 25.0 ms in
`rbbb`). The script does not accept `--check-only`, since each variant needs
its own run.

```bash
./regression/regressionTest.sh
```

## Stack

- myocardium model: `myocardiumModel monodomain`
- ionic model: `BuenoOrovio`
- conduction system: `purkinjeGraphModel` with `monodomain1DSolver`, graph
  `purkinjeGraph` (a symlink to `purkinjeGraph.lbbb` or `purkinjeGraph.rbbb`,
  set by `Allrun`)
- ECG: `ecgSolver pseudoECG` in the `ECG` entry of `constant/ecgProperties`

The electro dictionaries (`constant/electroProperties`,
`myocardiumProperties`, `ionicProperties`, `conductionSystemProperties`,
`ecgProperties`) never change between variants — `conductionSystemProperties`
always reads `graphFile purkinjeGraph;`. Only the graph file differs.

Purkinje conduction and junction coupling: `purkinjeConductivity 0.4` S/m
(~3.3 m/s along the tree) and `pvjRadius 1.65e-3`, which
holds at least three cell centres at every junction.

## Mesh and anatomy fields

`Allrun` runs `../../prepareHeartMesh` (which writes the heart mesh and
fields from `../../mesh/heartTorso`, see `../../README.md`) and copies from
`../../mesh/` only what this case reads: `constant/polyMesh`, `0/tm`,
`0/Conductivity`, and the baseline `constant/purkinjeGraph` (as
`purkinjeGraph.healthy`, the source both variants are derived from). The
other anatomy fields there (`fiber`, `sheet`, `sheetNormal`, `tv`,
`apicobasal`) are not read by this case and are not copied.

## Tissue heterogeneity

`ionicHeterogeneity` in `constant/ionicProperties` (`mode namedRegions;`) classifies
cells into `endocardialCells`/`mCells`/`epicardialCells` regions
(`range (0 0.3)`/`range (0.3 0.7)`/`range (0.7 1)`) from `field t;`,
`system/setExprFieldsDict`'s
`t = 1 - tm` (`tm`: 0 at epicardium, 1 at endocardium — the opposite
orientation `ionicHeterogeneity` requires).

## Bundle-branch-block graph derivation

`Allrun` derives both `constant/purkinjeGraph.lbbb` and
`constant/purkinjeGraph.rbbb` from `purkinjeGraph.healthy` every run (a
single `awk` pass, no Python dependency), then symlinks
`constant/purkinjeGraph` to whichever was requested.

`purkinjeGraph`'s `rootNode` has exactly two direct branches — the left-
and right-bundle roots. Zeroing either branch's root-adjacent edge
conductance fully disconnects that ventricle's tree from the root (it's a
tree — no alternate path exists). The edge indices below were derived by
BFS-partitioning the graph from each of `rootNode`'s two neighbours and
checking which partition contains the node coincident with the LV/RV
growth seed.

- LBB bridge = `conductionEdges[0]` → disconnects the LV subtree (LBBB)
- RBB bridge = `conductionEdges[15]` → disconnects the RV subtree (RBBB)

`severBundleBranch()` in `Allrun` verifies the target edge connects the
expected node pair before zeroing it, and aborts instead of zeroing the
wrong edge if the baseline graph is ever regenerated with different node
numbering.

## ECG electrodes

`ECG.electrodePositions` (`constant/ecgProperties`) are placed by angle around the LV long
axis in the LV frame (`L` apex-to-base, `S` LV centre to RV centre, anterior
`A = L x S`, here `-z`): V1..V6 at 35, 65, 100, 135, 170, 205 deg from `S`
toward `A`, each at its own apex-base height, 21 to 30 mm from the nearest
tissue.

## Execution

```bash
./Allrun lbbb
./Allrun rbbb
./Allrun lbbb parallel
```

`python3 setup/plot_pseudo_ecg.py --case-dir .` plots the pseudo-ECG of a finished run.

## Notes on dictionary entries

`system/injectionProbe` holds two probes. Probe 0 is the LV septal cell
near graph PMJ node 359, blocked in `lbbb`; probe 1 is the RV tissue cell near
graph PMJ node 13973, blocked in `rbbb`. The intact side activates before the
regression cutoff in each variant. `conductionSystemProperties` uses the Purkinje
conduction velocity and `pvjRadius` of `../../electroHeart` (see its
README).
