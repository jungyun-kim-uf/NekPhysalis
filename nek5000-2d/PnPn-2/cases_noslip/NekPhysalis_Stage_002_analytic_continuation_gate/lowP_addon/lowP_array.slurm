#!/bin/bash
#SBATCH --job-name=NP002_lowP
#SBATCH --nodes=1
#SBATCH --ntasks=32
#SBATCH --ntasks-per-node=32
#SBATCH --time=04:00:00
#SBATCH --array=0-4%5
set -euo pipefail
orders=(03 05 06 08 10)
: "${NP002_ROOT:?}"
cd "$NP002_ROOT/probes/P${orders[${SLURM_ARRAY_TASK_ID:?}]}_extension"
export SLURM_SUBMIT_DIR="$PWD"
exec >"slurm_${SLURM_JOB_ID}.log" 2>"slurm_${SLURM_JOB_ID}.err"
exec bash ./probe.slurm
