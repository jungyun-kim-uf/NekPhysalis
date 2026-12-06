#!/usr/bin/env bash
#SBATCH --job-name=STAGE10K
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --array=0-4%5
#SBATCH --time=04:00:00
#SBATCH --output=stage10k_%A_%a.out
#SBATCH --error=stage10k_%A_%a.err
#SBATCH --kill-on-invalid-dep=yes
set -euo pipefail
: "${K10_CODE:?}" "${K10_B:?}" "${K10_D:?}" "${K10_CAPTURE:?}" "${K10_OUT:?}" "${K10_PYTHON:?}"
[[ "${SLURM_CPUS_PER_TASK:-0}" == 32 && "${SLURM_NTASKS:-0}" == 1 ]] || exit 2
# All cases independent. The capture is existing input, never rerun.
test "$(cat "$K10_CAPTURE/QH_COMPLETE")" = "40000 32"
test -s "$K10_CAPTURE/TG_COMPLETE"
labels=(K3_AB_HYBRID K4_AB_WEAK K5_AB_PRESSURE K8_PRESSURE_DIV K9_PRESSURE_DIV_RAMP)
forms=(hybrid weak hybrid hybrid hybrid)
modes=(ab ab pressure pressure_div pressure_div)
shells=(E5_VP E5_LS E5_VP E5_VP E5_VP)
transitions=(instant instant instant instant relaxed)
i="${SLURM_ARRAY_TASK_ID:?}"
[[ "$i" =~ ^[0-4]$ ]] || exit 2
export OMP_NUM_THREADS=32 OPENBLAS_NUM_THREADS=32 MKL_NUM_THREADS=32 BLIS_NUM_THREADS=32
srun --nodes=1 --ntasks=1 --cpus-per-task=32 --cpu-bind=cores \
 "$K10_PYTHON" "$K10_CODE/Stage10K.py" --b "$K10_B" --d "$K10_D" \
 --capture "$K10_CAPTURE" --case "${shells[i]}" --map-mode E5 \
 --momentum-form "${forms[i]}" --dynamic "${modes[i]}" \
 --transition "${transitions[i]}" --out "$K10_OUT/${labels[i]}" \
 --threads 32 --order "${K10_Q:-48}" --steps "${K10_STEPS:-30}"
