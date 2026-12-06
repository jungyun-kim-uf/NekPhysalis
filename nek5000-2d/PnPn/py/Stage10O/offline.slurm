#!/usr/bin/env bash
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --time=02:00:00
set -euo pipefail
export OMP_NUM_THREADS=32 OPENBLAS_NUM_THREADS=32 MKL_NUM_THREADS=32
[[ "${SLURM_CPUS_PER_TASK:-0}" == 32 ]]
exec "$O_PYTHON" "$O_CODE/$O_SCRIPT" "${@}"
