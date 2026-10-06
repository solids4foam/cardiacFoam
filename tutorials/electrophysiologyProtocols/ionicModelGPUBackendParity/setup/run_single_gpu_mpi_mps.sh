#!/usr/bin/env bash
# SPDX-License-Identifier: GPL-3.0-or-later
# Run inside a single-node Slurm allocation with the selected OpenFOAM build.
set -euo pipefail

script_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
benchmark_script="$script_dir/benchmark_single_gpu_mpi.py"
if [[ ${1:-} == --execution-pipeline ]]; then
    benchmark_script="$script_dir/benchmark_execution_pipeline.py"
    shift
fi
if [[ ${1:-} == --work-precision || ${1:-} == --sbdf2-accuracy || ${1:-} == --propagation || ${1:-} == --propagation-parity || ${1:-} == --timestep-boundary || ${1:-} == --ionic-controls || ${1:-} == --rush-larsen-fusion || ${1:-} == --gpu-timeline ]]; then
    if [[ $1 == --sbdf2-accuracy ]]; then
        benchmark_script="$script_dir/benchmark_sbdf2_accuracy.py"
    elif [[ $1 == --propagation ]]; then
        benchmark_script="$script_dir/benchmark_propagation.py"
    elif [[ $1 == --propagation-parity ]]; then
        benchmark_script="$script_dir/verify_propagation_parity.py"
    elif [[ $1 == --timestep-boundary ]]; then
        benchmark_script="$script_dir/find_timestep_boundary.py"
    elif [[ $1 == --ionic-controls ]]; then
        benchmark_script="$script_dir/benchmark_ionic_controls.py"
    elif [[ $1 == --rush-larsen-fusion ]]; then
        benchmark_script="$script_dir/benchmark_rush_larsen_fusion.py"
    elif [[ $1 == --gpu-timeline ]]; then
        benchmark_script="$script_dir/benchmark_gpu_timeline.py"
    else
        benchmark_script="$script_dir/benchmark_work_precision.py"
    fi
    shift
fi
# Apply ownership checks to every mode, including --execution-pipeline.
exec 9>/home/simao/cardiacFoam-runs/.single-gpu-benchmark.lock
flock -n 9 || { echo 'Another benchmark owns the GPU lock.' >&2; exit 2; }
gpu_processes=$(nvidia-smi --query-compute-apps=pid --format=csv,noheader)
if [[ -n $gpu_processes ]]; then
    echo 'GPU compute processes are already active; leave them untouched.' >&2
    exit 2
fi
output_dir=""
resume_existing=0
arguments=("$@")
for ((i=0; i<${#arguments[@]}; ++i)); do
    if [[ ${arguments[i]} == --output ]]; then
        output_dir=${arguments[i+1]:-}
    fi
    if [[ ${arguments[i]} == --resume && ( $benchmark_script == "$script_dir/verify_propagation_parity.py" || $benchmark_script == "$script_dir/benchmark_rush_larsen_fusion.py" || $benchmark_script == "$script_dir/benchmark_gpu_timeline.py" ) ]]; then
        resume_existing=1
    fi
done
if [[ -z $output_dir ]]; then
    echo 'Provide --output and the benchmark_single_gpu_mpi.py arguments.' >&2
    exit 2
fi
if [[ -e $output_dir && $resume_existing == 0 ]]; then
    echo 'Output must be a new directory.' >&2
    exit 2
fi
if pgrep -f '(^|/)nvidia-cuda-mps-server([[:space:]]|$)' >/dev/null; then
    echo 'An MPS server already exists; this runner leaves it untouched.' >&2
    exit 2
fi

mps_runtime_dir=$(mktemp -d /tmp/cardiac-ionic-mps.XXXXXXXX)
export CUDA_MPS_PIPE_DIRECTORY=$mps_runtime_dir/pipe
export CUDA_MPS_LOG_DIRECTORY=$mps_runtime_dir/log
mkdir -m 700 "$CUDA_MPS_PIPE_DIRECTORY" "$CUDA_MPS_LOG_DIRECTORY"
mps_started=0
cleanup()
{
    if [[ $mps_started == 1 ]]; then
        printf 'quit\n' | nvidia-cuda-mps-control > "$CUDA_MPS_LOG_DIRECTORY/shutdown.log" 2>&1 || true
    fi
    if [[ -d $output_dir ]]; then
        mps_archive="$output_dir/mps-runtime"
        if [[ -e $mps_archive ]]; then
            mps_archive="$output_dir/mps-runtime-${SLURM_JOB_ID:-resumed}"
        fi
        cp -a "$CUDA_MPS_LOG_DIRECTORY" "$mps_archive"
    fi
    rm -rf -- "$mps_runtime_dir"
}
trap cleanup EXIT
# Keep the private service inside the allocation on nodes without task affinity.
allocated_cpus=$(python3 "$script_dir/slurm_cpu_binding.py" cpu-list)
taskset --cpu-list "$allocated_cpus" nvidia-cuda-mps-control -d
mps_started=1

python3 "$benchmark_script" "$@" &
mpi_benchmark_pid=$!
while kill -0 "$mpi_benchmark_pid" 2>/dev/null; do
    date -u >> "$CUDA_MPS_LOG_DIRECTORY/monitor.log"
    server_pids=$(printf 'get_server_list\n' | nvidia-cuda-mps-control 2>/dev/null) || server_pids=""
    for server_pid in $server_pids; do
        [[ $server_pid =~ ^[0-9]+$ ]] || continue
        printf 'server %s clients:\n' "$server_pid" >> "$CUDA_MPS_LOG_DIRECTORY/monitor.log"
        printf 'get_client_list %s\n' "$server_pid" | nvidia-cuda-mps-control >> "$CUDA_MPS_LOG_DIRECTORY/monitor.log" 2>&1 || true
    done
    sleep 1
done
exit_code=0
wait "$mpi_benchmark_pid" || exit_code=$?
exit "$exit_code"
