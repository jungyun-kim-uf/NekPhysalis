#!/usr/bin/env bash
#SBATCH --job-name=physalis10E
#SBATCH --nodes=1
#SBATCH --ntasks=32
#SBATCH --ntasks-per-node=32
#SBATCH --cpus-per-task=1
#SBATCH --array=0-4%5
#SBATCH --time=02:00:00
#SBATCH --output=slurm_%A_%a.out
#SBATCH --error=slurm_%A_%a.err
set -euo pipefail
pkg="${1:?package directory required}"
out="${2:?output directory required}"
cases=(E1_U_ONLY E2_P_CORE E3_UP_CORE E4_UP_ALL E5_UP_SOLVED)
case_name="${cases[${SLURM_ARRAY_TASK_ID:?}]}"
test "${SLURM_NTASKS:?}" = 32
cd "$out"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
python3 "$pkg/Stage10E.py" check --out "$out"
test ! -e "$out/$case_name/TE_COMPLETE"
echo "STAGE10E $case_name: allocation 32, 10 basis fits, 32 evaluations, no CFD steps"
srun --ntasks=10 --cpus-per-task=1 --kill-on-bad-exit=1 python3 "$pkg/Stage10E.py" fit --out "$out" --case "$case_name"
python3 "$pkg/Stage10E.py" merge --out "$out" --case "$case_name"
srun --ntasks=32 --cpus-per-task=1 --kill-on-bad-exit=1 python3 "$pkg/Stage10E.py" evaluate --out "$out" --case "$case_name"
python3 "$pkg/Stage10E.py" analyze --out "$out" --case "$case_name"
test -s "$out/$case_name/TE_COMPLETE"
