#!/usr/bin/env bash
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --time=04:00:00
set -euo pipefail
[[ "${SLURM_CPUS_PER_TASK:-0}" == 32 ]] || { echo "requires 32 CPUs" >&2; exit 2; }
export OMP_NUM_THREADS=32 OPENBLAS_NUM_THREADS=32 MKL_NUM_THREADS=32 NUMEXPR_NUM_THREADS=32
exec "$P_PYTHON" "$P_CODE/$1" "${@:2}"
