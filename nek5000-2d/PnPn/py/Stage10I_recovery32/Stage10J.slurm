#!/usr/bin/env bash
#SBATCH --job-name=STAGE10J
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --array=0-4%5
#SBATCH --time=04:00:00
#SBATCH --output=stage10j_%A_%a.out
#SBATCH --error=stage10j_%A_%a.err
#SBATCH --kill-on-invalid-dep=yes
set -euo pipefail
: "${J10_CODE:?}" "${I10_B:?}" "${I10_D:?}" "${J10_OUT:?}" "${J10_CAPTURE:?}" "${J10_AUDIT:?}"
[[ "${SLURM_CPUS_PER_TASK:-0}" == 32 && "${SLURM_NTASKS:-0}" == 1 ]] || exit 2
test -s "$J10_AUDIT"
test -s "$J10_CAPTURE/TG_COMPLETE"
test "$(cat "$J10_CAPTURE/QH_COMPLETE")" = "40000 32"
# Check mature samples explicitly; a short capture audit is not sufficient.
python3 -c 'import json,sys; d=json.load(open(sys.argv[1])); assert {"20000","40000"} <= set(d["samples"])' "$J10_AUDIT"
labels=(J1_STRONG_E5_VP J2_WEAK_BASE J3_WEAK_E5 J4_WEAK_E5_VP J5_HYBRID_E5_VP)
forms=(strong weak weak weak hybrid)
maps=(E5 BASE E5 E5 E5)
shells=(E5_VP E5_LS E5_LS E5_VP E5_VP)
i="${SLURM_ARRAY_TASK_ID:?}"
[[ "$i" =~ ^[0-4]$ ]] || exit 2
export OMP_NUM_THREADS=32 OPENBLAS_NUM_THREADS=32 MKL_NUM_THREADS=32 BLIS_NUM_THREADS=32
srun --nodes=1 --ntasks=1 --cpus-per-task=32 --cpu-bind=cores \
  python3 "$J10_CODE/Stage10J.py" --b "$I10_B" --d "$I10_D" \
    --capture "$J10_CAPTURE" --case "${shells[i]}" --map-mode "${maps[i]}" \
    --momentum-form "${forms[i]}" --out "$J10_OUT/${labels[i]}" \
    --threads 32 --order "${J10_Q:-48}"
