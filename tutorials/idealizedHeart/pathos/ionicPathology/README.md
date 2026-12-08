# Ionic pathologies on the idealized biventricular heart

## What it does

Monodomain tissue simulation modelling acute ischemia or Brugada syndrome
type-1 via `ionicConstantOverrides` on the `TNNP` ionic model, with
pseudo-ECG output and a coupled (unmodified) Purkinje network. Two variants
of the same case, selected at run time; no default — see Execution below.

- **Exercises:** no code path of its own: the monodomain tissue, cable
  Purkinje network and pseudo-ECG of `../../electroHeart`, with TNNP in the
  tissue and `ionicConstantOverrides` (global and `epicardialCells` scopes).
- **Use it for:** acute ischemia and Brugada parametrisations on the whole
  heart, and as a starting point for other ionic pathologies expressed as
  constant overrides.

## Regression

Tier: `none`.

None. The solver path (monodomain tissue, `monodomain1DSolver` Purkinje
network, `reactionDiffusionPvjCoupler`, pseudo-ECG on this mesh) is checked by
[`electroHeart`](../../electroHeart/README.md) (full), and
`ionicConstantOverrides` (a global scale, a named-region set and a
named-region scale) by
[`ionicHeterogeneity`](../../../electrophysiologyProtocols/ionicHeterogeneity/README.md)
(standard, its `./Allrun overrides` run). What this case adds is the two
pathology parametrisations, not a code path.

## Stack

- electro model: `monodomainSolver`
- ionic model: `TNNP` (tissue); `BuenoOrovio` (Purkinje network — unchanged
  between variants)
- conduction system: `purkinjeGraphModel` with `monodomain1DSolver`,
  unmodified `graphFile purkinjeGraph` — unlike `../conductionBlock`,
  neither variant here touches the graph
- ECG: `ecgSolver pseudoECG` in the `ECG` entry of `constant/ecgProperties`

`constant/electroProperties`, `myocardiumProperties`,
`conductionSystemProperties` and `ecgProperties` are plain files shared by the
two variants. `constant/ionicProperties` (the myocardium's cell model) is a
link, set by `Allrun`, to either `ionicProperties.ischemia` or
`ionicProperties.brugada`; it is listed in the case's `.gitignore`, and
`Allclean` removes it. There is no default variant. The two
files are identical except for the `ionicConstantOverrides` block:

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
(~3.3 m/s along the tree) and `pvjRadius 1.65e-3`, the smallest junction
radius valid on this mesh.

## Tissue heterogeneity

`ionicHeterogeneity` in `ionicProperties.*` (`mode namedRegions;`) classifies
cells into `endocardialCells`/`mCells`/`epicardialCells` regions
(`range (0 0.3)`/`range (0.3 0.7)`/`range (0.7 1)`) from `field t;`,
`system/setExprFieldsDict`'s
`t = 1 - tm` (`tm`: 0 at epicardium, 1 at endocardium — the opposite
orientation `ionicHeterogeneity` requires). `epicardialCells` is also
where the `brugada` variant's `g_to`/`g_CaL` override applies.

## Mesh and anatomy fields

`Allrun` runs `../../prepareHeartMesh` (which writes the heart mesh and
fields from `../../mesh/heartTorso`, see `../../README.md`) and copies from
`../../mesh/` only what this case reads: `constant/polyMesh`, `0/tm`,
`0/Conductivity` and `constant/purkinjeGraph`, as-is (no graph modification
for either variant here).

## ECG electrodes

`ECG.electrodePositions` (`constant/ecgProperties`) are placed by angle around the LV long
axis in the LV frame (`L` apex-to-base, `S` LV centre to RV centre, anterior
`A = L x S`, here `-z`): V1..V6 at 35, 65, 100, 135, 170, 205 deg from `S`
toward `A`, each at its original apex-base height and 25 mm from the nearest
tissue.

## Execution

```bash
./Allrun ischemia
./Allrun brugada
./Allrun ischemia parallel
```

`python3 setup/plot_pseudo_ecg.py --case-dir .` plots the pseudo-ECG of a finished run.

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

The Purkinje conduction velocity and `pvjRadius` follow `../../electroHeart`
(see its README).
