#!/usr/bin/env bash
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --time=04:00:00
set -euo pipefail
export OMP_NUM_THREADS=32 OPENBLAS_NUM_THREADS=32 MKL_NUM_THREADS=32
"$N_PYTHON" "$N_CODE/Stage10N.py" --d "$N_D" --capture "$N_CAPTURE" --out "$N_OUT/$N_CASE" --case "$N_CASE" --order 48 --threads "${SLURM_CPUS_PER_TASK:?}"
