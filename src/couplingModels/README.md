# couplingModels

The link between the two kinds of cell-level model. It holds headers only; there is no compiled library.

## What's available

- `electromechanicalSignalProvider.H`: the `ElectromechanicalSignalProvider` contract. `ionicModel` implements it and `activeTensionModel` reads from it, so a tension model gets `Vm` or `Cai` without depending on a particular cell model.

Prescribed providers are independent of the execution mode. An ionic provider
checks that the tension model uses the same scalar or batched mode. A composite
provider checks each member. For exchange within a trial stage see
[cellOdeModels](../cellOdeModels/README.md).

## What this does not own

- The couplers between electrical domains (Purkinje, ECG, bath): [electroModels/electroCouplers](../electroModels/electroCouplers/README.md).
