# Ionic pathologies on the idealized biventricular heart

## What it does

Monodomain tissue simulation modelling acute ischemia or Brugada syndrome
type-1 via `ionicConstantOverrides` on the `TNNP` ionic model, with
pseudo-ECG output and a coupled (unmodified) Purkinje network. Two cases on
the same heart:

| Case | Pathology |
|---|---|
| [`ischemia/`](ischemia/README.md) | acute ischemia, overrides applied globally |
| [`brugada/`](brugada/README.md) | Brugada syndrome type-1, `g_Na` globally and `g_to`/`g_CaL` in `epicardialCells` |

The two cases are identical except for the `ionicConstantOverrides` block of
`constant/ionicProperties`:

```bash
diff -r ischemia/constant brugada/constant
```

- **Exercises:** no code path of its own: the monodomain tissue, cable
  Purkinje network and pseudo-ECG of `../../electroHeart/monodomain`, with
  TNNP in the tissue and `ionicConstantOverrides` (global and
  `epicardialCells` scopes).
- **Use it for:** acute ischemia and Brugada parametrisations on the whole
  heart, and as a starting point for other ionic pathologies expressed as
  constant overrides.

## Regression

Tier: `none` for both cases.

The solver path (monodomain tissue, `monodomain1DSolver` Purkinje
network, `reactionDiffusionPvjCoupler`, pseudo-ECG on this mesh) is checked by
[`electroHeart/monodomain`](../../electroHeart/monodomain/README.md) (full),
and `ionicConstantOverrides` (a global scale, a named-region set and a
named-region scale) by
[`ionicHeterogeneity`](../../../electrophysiologyProtocols/ionicHeterogeneity/README.md)
(standard, its `./Allrun overrides` run). What these cases add is the two
pathology parametrisations, not a code path.

## Stack

- myocardium model: `myocardiumModel monodomain`
- ionic model: `TNNP` (tissue); `BuenoOrovio` (Purkinje network, the same in
  both cases)
- conduction system: `purkinjeGraphModel` with `monodomain1DSolver`,
  unmodified `graphFile purkinjeGraph` — unlike `../conductionBlock`,
  neither case touches the graph
- ECG: `ecgSolver pseudoECG` in the `ECG` entry of `constant/ecgProperties`

The overrides of each case:

- **ischemia**: early ischemic zone (10-15 min) — `K_o` 5.4→8.0 mM
  (hyperkalemia), `g_Na`/`g_CaL` ×0.6, `g_K1` ×2.0, `P_NaK` ×0.5, applied
  globally. References: Ferrero et al. 1996, Trenor et al. 2010,
  Rodriguez et al. 2006.
- **brugada**: type-1 pattern — `g_Na` ×0.2 globally (SCN5A
  loss-of-function), `g_to` ×6.0 and `g_CaL` ×0.5 restricted to
  `epicardialCells` (I_to gain-of-function tips the plateau past the
  bifurcation point, causing epicardial dome loss and transmural
  dispersion of repolarisation). References: Coronel et al. 2009,
  Shimizu & Antzelevitch 1999.

Purkinje conduction and junction coupling: `purkinjeConductivity 0.4` S/m
(~3.3 m/s along the tree) and `pvjRadius 1.65e-3`, which
holds at least three cell centres at every junction.

## Tissue heterogeneity

`ionicHeterogeneity` in each case's `constant/ionicProperties` (`mode
namedRegions;`) classifies cells into
`endocardialCells`/`mCells`/`epicardialCells` regions
(`range (0 0.3)`/`range (0.3 0.7)`/`range (0.7 1)`) from `field t;`,
`system/setExprFieldsDict`'s
`t = 1 - tm` (`tm`: 0 at epicardium, 1 at endocardium — the opposite
orientation `ionicHeterogeneity` requires). `epicardialCells` is also
where the `brugada` case's `g_to`/`g_CaL` override applies.

## Mesh and anatomy fields

Each case's `Allrun` runs `../../../prepareHeartMesh` (which writes the heart
mesh and fields from `../../../mesh/heartTorso`, see `../../README.md`) and
copies from `../../../mesh/` only what the case reads: `constant/polyMesh`,
`0/tm`, `0/Conductivity` and `constant/purkinjeGraph`, as-is (no graph
modification here).

## ECG electrodes

`ECG.electrodePositions` (`constant/ecgProperties`) are placed by angle around the LV long
axis in the LV frame (`L` apex-to-base, `S` LV centre to RV centre, anterior
`A = L x S`, here `-z`): V1..V6 at 35, 65, 100, 135, 170, 205 deg from `S`
toward `A`, each at its own apex-base height, 21 to 30 mm from the nearest
tissue.

## Execution

```bash
cd ischemia           # or brugada
./Allrun
./Allrun parallel
python3 ../setup/plot_pseudo_ecg.py --case-dir .
```

## References for the parametrisations

- **brugada** (ten Tusscher-Noble-Noble-Panfilov 2004 parametrisation): the
  `g_Na` reduction (SCN5A loss of function) together with the epicardial `g_to`
  gain of function (x6) tips the plateau past the bifurcation point, causing
  complete dome loss in epicardial cells and transmural dispersion of
  repolarisation. Coronel et al. 2009; Shimizu & Antzelevitch 1999.
- **ischemia**: acidosis and ATP depletion depress `g_Na` and `g_CaL` (-40 %),
  hyperkalemia raises `K_o` and doubles `g_K1`, and Na/K-ATPase inhibition
  halves `P_NaK`. Ferrero et al. 1996; Trenor et al. 2010; Rodriguez et al.
  2006.

The Purkinje conduction velocity and `pvjRadius` follow
`../../electroHeart` (see its README).
