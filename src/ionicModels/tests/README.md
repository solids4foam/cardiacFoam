# CUDA Euler fusion parity

`TNNPEulerFusionParity.C` compares the original separate TNNP GPU RHS/Euler
kernels with the fused execution. It checks every state, rate and compact
support value at each update, then current extraction. Cases include 257
cells (a partial block), heterogeneous constants, internal/external voltage
integration and a host-state roundtrip.

It also tests the shared uniform-constant residency cache: initial/repeated
uploads, identical contents at a different address, in-place edits, signed
zero changes, device contents, and invalidation on free/reallocation.

After building CUDA-enabled libionicModels, select its library path and a
matching CUDA_HOME, then run:

```bash
wmake src/ionicModels/tests
"$FOAM_USER_APPBIN/testTNNPEulerFusion"
```

Run in a GPU-visible allocation. Success prints
`CUDA_CONSTANT_RESIDENCY_PASS` and `TNNP_EULER_FUSION_PARITY_PASS`; failure exits
nonzero. This target requires
CUDA and is not part of the ordinary CPU library build.
