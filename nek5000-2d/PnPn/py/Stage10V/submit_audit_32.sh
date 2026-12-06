#!/usr/bin/env bash
set -euo pipefail
[[ $# -eq 1 ]] || { echo "usage: $0 RESULTS_ROOT" >&2; exit 2; }
export V_CODE="$(cd "$(dirname "$0")" && pwd -P)"
export V_ROOT="$(realpath -e "$1")"
export V_OUT="$V_ROOT/stage10v_analysis_$(date +%Y%m%d_%H%M%S)"
export V_PYTHON="$(command -v python3)"
unset SBATCH_ACCOUNT SBATCH_QOS SBATCH_PARTITION SBATCH_DEPENDENCY SBATCH_ARRAY_INX SBATCH_NODES SBATCH_NTASKS SBATCH_NTASKS_PER_NODE SBATCH_CPUS_PER_TASK SBATCH_JOB_NAME SBATCH_OUTPUT SBATCH_ERROR SBATCH_EXPORT SBATCH_CHDIR
"$V_PYTHON" -c 'import numpy, scipy, threadpoolctl'
sbatch --parsable --chdir="$V_ROOT" "$V_CODE/audit.slurm"
