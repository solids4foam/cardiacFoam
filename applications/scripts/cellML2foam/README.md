# cellML2foam

`cellML2foam` converts CellML models into OpenFOAM-ready ionic model code. It
is designed for the cardiacFoam workflow and expects the user to create a
`state_map.txt` mapping after inspecting the generated `.mmt`/`ansic` output.

## What it does

- **cellml → mmt** using Myokit
- **mmt → ansic** using Myokit
- **ansic → openfoam** using a state map and Coccinelle rewrites
- Generates model wrapper files from templates

## Requirements

Install the following tools:

- `python3`
- `myokit` (CLI must be on PATH)
- `spatch` (Coccinelle, for source-to-source rewrites)

If `spatch` is unavailable, the pipeline fails at the ansic -> openfoam step.

## How to use

Run the utility from this directory:

```bash
cd $CARDIACFOAM_INST_DIR/applications/scripts/cellML2foam
```

where `$CARDIACFOAM_INST_DIR` is the location of the cardiacFoam installation.

### 1) Convert CellML to MMT

```bash
cellML2foam --from cellml --to mmt path/to/model.cellml
```

This writes `model.mmt`.

### 2) Create state_map.txt

Open the `.mmt` or `ansic/sim.c` and list the initial states in order. Create
`state_map.txt` in this directory, for example:

```text
0   V
1   CaMKt
2   Nai
3   Nass
```

### 3) Generate OpenFOAM code

```bash
cellML2foam --from mmt --to openfoam --model ModelName_Year model.mmt
```

Example:

```bash
cellML2foam --from mmt --to openfoam --model NashPanfilov_2004 nash_panfilov_2004.mmt
```

This produces:

- `<Model>_<Year>.H`
- `<Model>_<Year>Names.H`
- A new model folder with templated wrapper files

## Notes

- The utility expects `state_map.txt` to be in the **current working directory**.
- The `--model` value must be `ModelName_Year` and the year must be numeric.

## T-World 2025 external contraction

Run the optional [compact-kernel generator](src/tworld_compact.py) on the
native T-World 2025 header pair before installing the pair in the ionic
model. It retains the full standalone equations and adds a path that
accepts a separate occupancy or its rate. It checks the expected contraction
block and stops on incompatible layouts. The input directory must contain
the original `TWorld_2025.H` and `TWorld_2025Names.H` without the compact
extension. Keep the output separate and review both files together.

```sh
python3 src/tworld_compact.py "$native_headers" "$generated_headers"
```
