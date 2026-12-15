# listCellModelsVariables

Prints and writes the complete variable inventory of the configured ionic
model and, if present, the active-tension model. Useful for discovering
which state, algebraic, and constant variables are available for
`outputVariables` in `ionicProperties` and `activeTensionProperties`.

## What it does

1. Reads `constant/physicsProperties` to identify the active physics setup.
2. Reads the electro dictionaries (`electroProperties` and the files it
   declares, in `constant/`, or in `constant/<electroRegion>/` for
   `electroMechanicalModel`) and constructs the ionic model of
   `ionicProperties`.
3. Constructs the active-tension model of `activeTensionProperties` when the
   case has one: a single-cell case with `activeTension yes`, or any
   `electroMechanicalModel` case.
4. Reports three variable groups for each model:
   - **Constants** — fixed model parameters (with initial values)
   - **States** — ODE state variables (with initial values)
   - **Algebraic** — derived quantities computed each step
   - **Rates** — (active-tension models only) rate-of-change variables
5. Writes the same report to `postProcessing/listCellModelsVariables.txt`.

A verification cell model (`monodomainFDAManufactured`,
`bidomainFDAManufactured`, `bathBidomainFDAManufactured`) is reported as
such and not listed: it exists only for the manufactured-solution cases.

Supported `physicsProperties.type` values:

- `electroModel`
- `electroMechanicalModel`

A `myocardiumModel eikonal` heart reads no `ionicProperties` and has no cell
model to list.

## Usage

```bash
listCellModelsVariables -case <caseDir>
```

## Output

- Console: full variable report with indexed names and initial values.
- File: `postProcessing/listCellModelsVariables.txt` (same content).

## Notes

- Runs in serial only (`noParallel`).
- The model is instantiated with a single integration point and a nominal
  step size of `0.01` ms; no ODE steps are actually advanced.
- Variable names reported here are the keys accepted by `outputVariables`
  in `ionicProperties` and `activeTensionProperties`.
