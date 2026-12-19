# couplingModels

The link between the two kinds of cell-level model. It holds headers only; there is no compiled library.

## What's available

- `couplingSignal.H`: `CouplingSignal`, the one list of signals that cell models exchange (`Vm` in mV, `Cai` in mM, troponin binding rate in 1/ms, `Ta` in kPa, fibre stretch and its rate in 1/ms; for an ionic model with two cytosolic calcium regions, the calcium of each region in mM, the volume fraction of the first, and the troponin binding rate of each region in 1/ms). It includes nothing else.
- `electromechanicalSignalProvider.H`: the `ElectromechanicalSignalProvider` contract, a source of signals outside the cell system. The providers in the code supply `Vm`, `Cai` or both; an ionic model with two calcium regions also supplies the calcium of each region and the volume fraction of the first. `ionicModel` implements it and `activeTensionModel` reads from it, so a tension model gets `Vm` or `Cai` without depending on a particular cell model.

Prescribed providers are independent of the execution mode. An ionic provider
checks that the tension model uses the same scalar or batched mode. A composite
provider checks each member. For exchange within a trial stage see
[cellOdeModels](../cellOdeModels/README.md).

## What this does not own

- The couplers between electrical domains (Purkinje, ECG, bath): [electroModels/electroCouplers](../electroModels/electroCouplers/README.md).
