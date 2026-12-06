#!/usr/bin/env bash
#SBATCH --job-name=STAGE10I
#SBATCH --nodes=1
#SBATCH --ntasks=32
#SBATCH --ntasks-per-node=32
#SBATCH --cpus-per-task=1
#SBATCH --array=0-4%5
#SBATCH --time=02:00:00
#SBATCH --output=stage10i_%A_%a.out
#SBATCH --error=stage10i_%A_%a.err
set -euo pipefail
: "${I10_CODE:?}" "${I10_B:?}" "${I10_D:?}" "${I10_OUT:?}"
[[ "${SLURM_NTASKS:-0}" == 32 ]] || exit 2
cases=(E5_LS E5_RADIAL E5_VELOCITY E5_VP E5_VP_DIV)
case="${cases[${SLURM_ARRAY_TASK_ID:?}]}"
args=(--b "$I10_B" --d "$I10_D" --case "$case" --out "$I10_OUT/$case" --threads 32 --order "${I10_Q:-32}")
if [[ -n "${I10_CAPTURE:-}" ]]; then
  args+=(--capture "$I10_CAPTURE")
fi
export OMP_NUM_THREADS=32 OPENBLAS_NUM_THREADS=32 MKL_NUM_THREADS=32 BLIS_NUM_THREADS=32
srun --nodes=1 --ntasks=1 --ntasks-per-node=1 --cpus-per-task=32 --cpu-bind=cores \
  python3 "$I10_CODE/Stage10I.py" "${args[@]}"
