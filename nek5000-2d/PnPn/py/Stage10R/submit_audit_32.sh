#!/usr/bin/env bash
set -euo pipefail
[[ $# -eq 1 ]] || { echo "usage: $0 RESULTS_ROOT" >&2; exit 2; }
export R_CODE="$(cd "$(dirname "$0")" && pwd -P)"
export R_ROOT="$(realpath "$1")"
export R_OUT="$R_ROOT/stage10r_analysis_$(date +%Y%m%d_%H%M%S)"
export R_PYTHON="$(command -v python3)"
unset SBATCH_ACCOUNT SBATCH_QOS SBATCH_PARTITION SBATCH_DEPENDENCY SBATCH_ARRAY_INX
"$R_PYTHON" -c 'import numpy, scipy, threadpoolctl'
sbatch --parsable --chdir="$R_ROOT" "$R_CODE/audit.slurm"
