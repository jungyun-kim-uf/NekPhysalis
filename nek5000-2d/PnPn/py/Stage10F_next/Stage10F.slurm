#!/bin/bash
#SBATCH --job-name=stage10f
#SBATCH --nodes=1
#SBATCH --ntasks=32
#SBATCH --ntasks-per-node=32
#SBATCH --cpus-per-task=1
#SBATCH --array=0-3%4
#SBATCH --output=stage10f-%A_%a.out
set -euo pipefail
: "${F10_CODE:?Set F10_CODE to absolute Stage10F_next directory}"
: "${F10_B:?Set F10_B to absolute 10B result directory}"
: "${F10_D:?Set F10_D to absolute 10D result directory}"
: "${F10_OUT:?Set F10_OUT to fresh output parent}"
cases=(CONTROL CUT_DEFECT FULL_DEFECT CUT_E5)
case="${cases[$SLURM_ARRAY_TASK_ID]}"
mkdir -p "$F10_OUT"
# Offline dense matrix job, NOT 32 MPI CFD ranks. One Python process,
# 32 allocated CPUs for BLAS; do not run 32 duplicate Python processes.
srun --ntasks=1 --cpus-per-task=32 --cpu-bind=cores \
    python3 "$F10_CODE/Stage10F.py" --b "$F10_B" --d "$F10_D" \
      --out "$F10_OUT/$case" --case "$case" --threads 32 --order 48
