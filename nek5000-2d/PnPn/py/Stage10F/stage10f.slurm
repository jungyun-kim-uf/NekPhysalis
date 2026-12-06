#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks=32
#SBATCH --ntasks-per-node=32
#SBATCH --cpus-per-task=1
#SBATCH --array=0-3%4
set -euo pipefail
export OMP_NUM_THREADS=32 OPENBLAS_NUM_THREADS=32 MKL_NUM_THREADS=32
modes=(native adjoint frozen coupled)
mode=${modes[$SLURM_ARRAY_TASK_ID]}
python3 "$1/stage10f.py" --input "$2" --mode "$mode" --out "$3/$mode"
