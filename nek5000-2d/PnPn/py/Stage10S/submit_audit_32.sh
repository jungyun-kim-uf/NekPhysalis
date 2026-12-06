#!/usr/bin/env bash
set -euo pipefail
[[ $# -eq 1 ]] || { echo "usage: $0 RESULTS_ROOT" >&2; exit 2; }
export S_CODE="$(cd "$(dirname "$0")" && pwd -P)"
export S_ROOT="$(realpath "$1")"
export S_OUT="$S_ROOT/stage10s_analysis_$(date +%Y%m%d_%H%M%S)"
export S_PYTHON="$(command -v python3)"
unset SBATCH_ACCOUNT SBATCH_QOS SBATCH_PARTITION SBATCH_DEPENDENCY SBATCH_ARRAY_INX
"$S_PYTHON" -c 'import numpy, scipy, threadpoolctl'
sbatch --parsable --chdir="$S_ROOT" "$S_CODE/audit.slurm"
