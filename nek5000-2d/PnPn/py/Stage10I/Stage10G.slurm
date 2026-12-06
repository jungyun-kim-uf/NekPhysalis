#!/usr/bin/env bash
#SBATCH --job-name=STAGE10G_MIXED
#SBATCH --nodes=1
#SBATCH --ntasks=32
#SBATCH --ntasks-per-node=32
#SBATCH --cpus-per-task=1
#SBATCH --array=0-4%5
#SBATCH --time=01:00:00
#SBATCH --output=stage10g_%A_%a.out
#SBATCH --error=stage10g_%A_%a.err
set -euo pipefail
: "${G10_CODE:?}" "${G10_D:?}" "${G10_OUT:?}"
[[ "${SLURM_NTASKS:-0}" == 32 ]] || exit 2
cases=(SPLIT_CONTROL MIXED PSPG SPLIT_E5 PSPG_E5)
case="${cases[${SLURM_ARRAY_TASK_ID:?}]}"
args=(--d "$G10_D" --case "$case" --out "$G10_OUT/$case" --threads 32 --order "${G10_Q:-48}")
if [[ -n "${G10_CAPTURE:-}" ]]; then
    : "${G10_B:?}"
    args+=(--capture "$G10_CAPTURE" --b "$G10_B")
fi
# One process, 32 CPU cores; do not launch 32 independent Python copies.
srun --nodes=1 --ntasks=1 --ntasks-per-node=1 --cpus-per-task=32 --cpu-bind=cores \
    python3 "$G10_CODE/Stage10G.py" "${args[@]}"
