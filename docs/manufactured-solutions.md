# Manufactured solutions

cardiacFoam verifies its monodomain, bidomain, bath-bidomain, eikonal and
lead-field ECG solvers against manufactured solutions: exact fields, with the
sources that make them exact, for which the solver error can be measured
directly. Each manufactured solution is defined once, as a sympy generator in
the [cardiac-mms](https://github.com/svcHeidi/cardiac-mms/blob/v1/README.md)
repository (release `v1`), and everything else is produced from it. That
repository needs Python only and does not depend on cardiacFoam, so any other
code can use it.

## Where things are

| You want to | Go to |
|---|---|
| read how each manufactured solution is built | the five construction documents of cardiac-mms: [monodomain](https://github.com/svcHeidi/cardiac-mms/blob/v1/docs/monodomain/monodomain_mms.pdf), [eikonal](https://github.com/svcHeidi/cardiac-mms/blob/v1/docs/eikonal/eikonal_mms.pdf), [bidomain](https://github.com/svcHeidi/cardiac-mms/blob/v1/docs/bidomain/bidomain_mms.pdf), [bidomain with a bath](https://github.com/svcHeidi/cardiac-mms/blob/v1/docs/bathBidomain/bathBidomain_mms.pdf), [lead-field ECG](https://github.com/svcHeidi/cardiac-mms/blob/v1/docs/leadField/leadField_mms.pdf) |
| use an exact solution in your own code | [`reference/`](https://github.com/svcHeidi/cardiac-mms/tree/v1/reference) of cardiac-mms: one NumPy-only module per case |
| change or add a manufactured solution | cardiac-mms: the sympy generators and their self-checks; "Creating a new manufactured solution" in its README and in every document, starting from `template_mms.py` |
| run a verification case in cardiacFoam | [`tutorials/manufacturedSolutions/`](../tutorials/manufacturedSolutions/README.md): grouped by equation, then one folder per geometry, each with `Allrun` and a regression |
| see how the solver compares with the exact solution | [`src/verificationModels/`](../src/verificationModels/README.md): the verifiers and the C++ reference headers |
| check that the C++ reference functions agree with the NumPy references | [`tutorials/manufacturedSolutions/parity/`](../tutorials/manufacturedSolutions/parity): OpenFOAM applications that evaluate the compiled headers |

## Cases

The tutorial cases are folders of `tutorials/manufacturedSolutions/`.

| Model | Case | Generator | Tutorial case |
|---|---|---|---|
| monodomain | FDA cube, d = 1, 2, 3 | `fda_monodomain_mms.py` | `monodomain/cube` (`-field fda`), `monodomain/coupled1D3DCube` |
| monodomain | rotated anisotropic cube | `rotated_monodomain_mms.py` | `monodomain/cube` (`-field anisotropic`) |
| monodomain | sealed spherical shell | `shell_monodomain_mms.py` | `monodomain/sphericalShell`, `monodomain/coupled1D3DShell` |
| monodomain | pseudo-ECG reference | `pseudo_ecg_mms.py` | `monodomain/cube` |
| monodomain | Purkinje graph | `graph_monodomain_mms.py` | `monodomain/coupled1D3DCube` |
| monodomain | 1D–3D Purkinje–myocardium junction | `coupled_1d3d_mms.py` | `monodomain/coupled1D3DCube`, `monodomain/coupled1D3DShell` |
| eikonal | Cartesian cube, d = 1, 2, 3 | `cartesian_eikonal_mms.py` | `eikonal/cube` |
| eikonal | eikonal-driven ECG reference | `eikonal_ecg_mms.py` | `eikonal/cube` |
| eikonal | sealed spherical shell, any `c0` | `shell_eikonal_mms.py` | `eikonal/sphericalShell` |
| eikonal | radial field around a held ball in a sealed sphere | `radial_eikonal_mms.py` | `eikonal/coupled1D3DSphere` |
| bidomain | FDA cube, d = 1, 2, 3 | `fda_bidomain_mms.py` | `bidomain/cube` |
| bidomain | sealed spherical shell, unequal anisotropy ratios | `shell_bidomain_mms.py` | `bidomain/sphericalShell` |
| bath bidomain | heart slab between two bath slabs | `fda_bath_bidomain_mms.py` | `bathBidomain/slab` |
| bath bidomain | heart shell between a bath ball and an outer bath | `bath_shell_bidomain_mms.py` | `bathBidomain/sphericalShell` |
| lead-field ECG | insulated slab and layered torso | `slab_leadfield_mms.py` | `leadFieldECG` (`-problem slab\|layered`) |
| lead-field ECG | heart shell between a bath ball and an outer bath | `shell_mms.py` | `leadFieldECG/sphericalShell` |

`electromechanics/totalLagrangianEM` has no generator; its reference is in
`src/verificationModels/`.

## How the pieces connect

```text
cardiac-mms: *_mms.py  (sympy, checked before writing)
   ├── reference/*.py        NumPy exact solutions, for any code
   ├── latex/*.tex           formulas printed by the five documents
   └── C++ reference headers src/verificationModels/**/*Reference.H  (this repository)
```

The C++ headers are generated, whole or between
`// BEGIN GENERATED <name>` and `// END GENERATED <name>` markers, and
`python <generator> --check <header>` fails if a header no longer matches its
generator. Edit the generator in cardiac-mms, not the header or the formulas
in a README.

## Check or regenerate the headers

Use the `v1` release of cardiac-mms and point `CARDIACFOAM_ROOT` at this
repository:

```bash
git clone --branch v1 https://github.com/svcHeidi/cardiac-mms.git
cd cardiac-mms
python3 -m venv .venv && .venv/bin/pip install -r requirements.txt
export CARDIACFOAM_ROOT=/path/to/cardiacFoam
.venv/bin/python fda_monodomain_mms.py --check $CARDIACFOAM_ROOT/src/verificationModels/monodomainVerification/manufacturedFDAReference.H
.venv/bin/python -m pytest -m cardiacfoam
```

`--write PATH` rewrites the generated regions of a header after running every
self-check; the second command runs every test that compares a generator with
this repository: the headers, the tutorial dictionaries and, where OpenFOAM is
installed, the parity applications.

## Parity harness

[`tutorials/manufacturedSolutions/parity/`](../tutorials/manufacturedSolutions/parity)
holds the OpenFOAM applications `mmsParity` and `pvjContinuumParity`. They
evaluate the compiled C++ reference functions and the class
`pvjContinuumReference`, and the tests of cardiac-mms compare the result with
its NumPy references; with `CARDIACFOAM_ROOT` set they import this harness.
`CARDIAC_MMS_ROOT=/path/to/cardiac-mms pytest tutorials/manufacturedSolutions/parity/test_parity.py`
runs its smoke tests, which fail rather than skip without OpenFOAM or without
the cardiac-mms modules. `CARDIAC_MMS_ROOT` is the top directory of a checkout
and is not needed when those modules are already importable; the OpenFOAM
`bashrc` is `/Volumes/OpenFOAM-v2412/etc/bashrc` unless
`CARDIAC_OPENFOAM_BASHRC` names another.

## Quick start

```bash
git clone --branch v1 https://github.com/svcHeidi/cardiac-mms.git
cd cardiac-mms
python3 -m venv .venv && .venv/bin/pip install -r requirements.txt
.venv/bin/python shell_eikonal_mms.py --self-check --c0 5
.venv/bin/python -c "from reference import fda_monodomain as m; print(m.Vm_d3(0.2, 0.3, 0.4, 0.1))"
```
