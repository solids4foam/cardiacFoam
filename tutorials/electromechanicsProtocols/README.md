# Electromechanics protocols

Small, fast electromechanics cases, each checking one mechanical ingredient
of the coupled model, such as boundary supports or the active-tension
response.

```text
electromechanicsProtocols/
├── springSupportedSlab/    Niederer slab on spring (solidSpringDashpot) end supports
└── eikonalIonicSlab/       the same slab, ionic cells excited by an eikonal activation
```

All cases here need cardiacFoam built with solids4foam.

## `springSupportedSlab/`

The Niederer et al. (2011) slab, activated by a plane wave along the fibres,
with both fibre-wise ends on `solidSpringDashpot` spring supports. Sweeping the
spring stiffness takes the twitch from isometric (no shortening) to free
shortening. The case checks that the spring force computed from the stress
field matches the spring law at every time step.

## `eikonalIonicSlab/`

The same slab and supports with `myocardiumModel eikonalIonic`: the eikonal
solves the activation once, and every cell integrates its TNNP model, with
its own voltage, from its activation time, together with its
`LandNiedererTWorld` tension. Two `ionicModels` blocks give the lower half of
the slab endocardial cells and the upper half epicardial cells.

## Regression

`springSupportedSlab` and `eikonalIonicSlab`: tier `full`, an expected skip
in `lightweight` build mode. Each case's README says what its regression
checks; `../README.md` gives the tiers.
