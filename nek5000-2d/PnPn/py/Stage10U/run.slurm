#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --time=04:00:00
#SBATCH --output=slurm_%j.out
#SBATCH --error=slurm_%j.err
set -euo pipefail
[[ "${SLURM_CPUS_PER_TASK:-0}" == 32 ]] || { echo "Expected 32 CPU cores"; exit 2; }
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
pkg=$1; shift
python3 "$pkg/transport_U.py" --workers 32 "$@"
