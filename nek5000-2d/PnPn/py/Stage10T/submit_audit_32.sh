#!/usr/bin/env bash
set -euo pipefail
[[ $# -eq 1 ]] || { echo "usage: $0 RESULTS_ROOT" >&2; exit 2; }
export T_CODE="$(cd "$(dirname "$0")" && pwd -P)"
export T_ROOT="$(realpath -e "$1")"
export T_OUT="$T_ROOT/stage10t_analysis_$(date +%Y%m%d_%H%M%S)"
export T_PYTHON="$(command -v python3)"
unset SBATCH_ACCOUNT SBATCH_QOS SBATCH_PARTITION SBATCH_DEPENDENCY SBATCH_ARRAY_INX SBATCH_NODES SBATCH_NTASKS SBATCH_NTASKS_PER_NODE SBATCH_CPUS_PER_TASK SBATCH_JOB_NAME SBATCH_OUTPUT SBATCH_ERROR SBATCH_EXPORT SBATCH_CHDIR
"$T_PYTHON" -c 'import numpy, scipy, threadpoolctl'
sbatch --parsable --chdir="$T_ROOT" "$T_CODE/audit.slurm"
