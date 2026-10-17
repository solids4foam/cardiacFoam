// Diagnostic stream wrappers. The included production CUDA translation unit is
// frozen in each run snapshot; macro renaming avoids exporting duplicate launch
// wrapper names. Its kernel definitions and equation body remain byte identical.
#define launchTWorldBatchKernel diagOriginalTWorldBatchKernel
#define launchTWorldEulerRhsKernel diagOriginalTWorldEulerRhsKernel
#define launchTWorldFusedEulerKernel diagOriginalTWorldFusedEulerKernel
#define launchTWorldFusedRushLarsenKernel diagOriginalTWorldFusedRushLarsenKernel
#define launchTWorldEulerStepKernel diagOriginalTWorldEulerStepKernel
#define launchTWorldScaleIonKernel diagOriginalTWorldScaleIonKernel
#define launchTWorldRushLarsenStepKernel diagOriginalTWorldRushLarsenStepKernel
#include "../../TWorldBatched/TWorldBatched_cuda.cu"
#undef launchTWorldBatchKernel
#undef launchTWorldEulerRhsKernel
#undef launchTWorldFusedEulerKernel
#undef launchTWorldFusedRushLarsenKernel
#undef launchTWorldEulerStepKernel
#undef launchTWorldScaleIonKernel
#undef launchTWorldRushLarsenStepKernel

namespace Foam
{
void launchTWorldFusedRushLarsenDiagnostic
(
    double t, double dt, const double* constants, const double* cellConstants,
    bool useCellConstants, int N, double* states, double* rates,
    double* support, bool solveVm, StimulusProtocolPOD stimulus,
    cudaStream_t stream
)
{
    tWorldFusedRushLarsenKernel<<<nBlocks(N), blockSize, 0, stream>>>
    (t, dt, constants, cellConstants, useCellConstants, N,
     states, rates, support, solveVm, stimulus);
    CUDA_LAUNCH_CHECK();
}

void launchTWorldFusedFinalDiagnostic
(
    double t, const double* constants, const double* cellConstants,
    bool useCellConstants, int N, double* states, double* rates,
    double* support, double* Im, bool solveVm,
    StimulusProtocolPOD stimulus, cudaStream_t stream
)
{
    tWorldFusedEulerKernel<false><<<nBlocks(N), blockSize, 0, stream>>>
    (t, 0.0, constants, cellConstants, useCellConstants, N,
     states, rates, support, Im, solveVm, stimulus);
    CUDA_LAUNCH_CHECK();
}
}
