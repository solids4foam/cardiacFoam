Build with `wmake src/ionicModels/tests/GrandiBoundary` and run
`testGrandiBoundary` inside a Slurm GPU allocation. The test attempts all
three backends at -47.13, -9 and zero mV, then adjacent/tiny signed and ordinary
voltages, with 1/257 cells, solved/prescribed voltage and resting/varied gates
and concentrations. The original source fails all nine boundary/backend groups.

Independent long-double exponential references cover late-sodium alpha,
calcium activation tau and five GHK expressions. Complete rates/support/current
and a real CUDA Rush–Larsen state update must stay finite and match host output.
The generic GHK harness accepts extra diagnostic voltage samples; the existing
TNNP/Trovato sample sets are unchanged. See `GRANDI_NUMERICAL_BOUNDARIES.md` for
the file rationale, tolerances, baseline proof and validation scope.
