#!/bin/bash -l
# Allocate the memory needed by the case when submitting this script.
set -eo pipefail

if [[ $# != 3 ]]; then
    printf 'Usage: sbatch betty.sbatch CASE TARGET NEW_OUTPUT_DIRECTORY\n' >&2
    exit 2
fi
module load arch/zen4
module load r/4.5.2
set -u

# Memory reservations can require multiple allocated CPUs. Restrict the
# actual benchmark and all of its children to one allowed logical CPU.
cpu=$(python3 -c 'import os; print(min(os.sched_getaffinity(0)))')
runner=${SCEPTRE_BENCH_RUNNER:?set SCEPTRE_BENCH_RUNNER to performance/run.py}
exec taskset -c "$cpu" python3 "$runner" "$@"
